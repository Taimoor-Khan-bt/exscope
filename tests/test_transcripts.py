"""Transcript exon numbering and HGVS positions.

Expected HGVS values below were worked out by hand from the toy layout:
exons [100,200) [300,400) [500,600) (0-based), CDS [150, 550) = 200 bp.
"""

import gzip
import subprocess
import sys

import pandas as pd
import pytest

from exscope.core import transcripts as tx_mod
from exscope.core.exon_coverage import load_transcript_coverage
from exscope.core.transcripts import (Transcript, overlap_fraction, read_targets,
                                      read_transcripts, select_transcript)
from conftest import GENES, requires_tools

EXONS = [(1, 100, 200), (2, 300, 400), (3, 500, 600)]


def _tx(strand):
    numbered = EXONS if strand == '+' else [(4 - n, s, e) for n, s, e in EXONS]
    return Transcript('NM_TEST.1', 'TEST', 'chr1', strand, numbered, cds_start=150, cds_end=550)


@pytest.mark.parametrize('g,expected', [
    (150, '1'), (199, '50'), (300, '51'), (549, '200'),         # exonic
    (100, '-50'), (99, '-51'),                                   # 5' UTR / upstream
    (560, '*11'), (600, '*51'),                                  # 3' UTR / downstream
    (200, '50+1'), (299, '51-1'),                                # splice sites
    (249, '50+50'), (250, '51-50'),                              # middle of a 100-bp intron
])
def test_hgvs_plus_strand(g, expected):
    assert _tx('+').hgvs_position(g) == expected


@pytest.mark.parametrize('g,expected', [
    (549, '1'), (500, '50'), (399, '51'), (150, '200'),
    (599, '-50'), (600, '-51'), (140, '*10'), (99, '*51'),
    (499, '50+1'), (400, '51-1'), (450, '50+50'), (449, '51-50'),
])
def test_hgvs_minus_strand(g, expected):
    assert _tx('-').hgvs_position(g) == expected


def test_hgvs_ranges_are_written_5_to_3():
    plus, minus = _tx('+'), _tx('-')
    assert plus.hgvs_range(300, 400) == 'c.51_150'
    assert minus.hgvs_range(300, 400) == 'c.51_150'
    assert plus.hgvs_range(280, 420) == 'c.51-20_150+20'
    assert minus.hgvs_range(150, 151) == 'c.200'


def test_noncoding_uses_n_prefix():
    nc = Transcript('NR_1.1', 'X', 'chr1', '+', EXONS)
    assert nc.hgvs_range(100, 200) == 'n.1_100'
    assert nc.hgvs_position(200) == '100+1'


def test_regions_cds_and_padding():
    plus, minus = _tx('+'), _tx('-')
    assert plus.regions('cds') == [(1, 150, 200), (2, 300, 400), (3, 500, 550)]
    assert minus.regions('cds') == [(1, 500, 550), (2, 300, 400), (3, 150, 200)]
    assert plus.regions('exon', padding=10)[0] == (1, 90, 210)
    # A 100-bp intron with 60-bp flanks: the flanks meet in the middle, no overlap
    r = plus.regions('exon', padding=60)
    assert r[0][2] == r[1][1] == 250


def test_utr_only_exons_are_dropped():
    t = Transcript('NM_2.1', 'X', 'chr1', '+', EXONS, cds_start=320, cds_end=550)
    assert [n for n, _, _ in t.regions('cds')] == [2, 3]
    assert [n for n, _, _ in t.regions('exon')] == [1, 2, 3]


# ---------------------------------------------------------------------------
# GTF reading and transcript choice
# ---------------------------------------------------------------------------

def _gtf_line(chrom, feature, start1, end1, strand, gene, tid, extra=''):
    return (f'{chrom}\ttest\t{feature}\t{start1}\t{end1}\t.\t{strand}\t.\t'
            f'gene_id "{gene}"; transcript_id "{tid}"; gene_name "{gene}"; {extra}\n')


@pytest.fixture
def gtf(tmp_path):
    lines = []
    # GENE1 (-): MANE transcript (3 exons) and a longer non-MANE one
    for n, (s, e) in enumerate([(5000, 5100), (3000, 3100), (1000, 1100)], 1):
        lines.append(_gtf_line('chr1', 'exon', s + 1, e, '-', 'GENE1', 'NM_10.2',
                               f'tag "MANE Select"; exon_number "{n}";'))
    lines.append(_gtf_line('chr1', 'CDS', 3001, 3100, '-', 'GENE1', 'NM_10.2', 'tag "MANE Select";'))
    for s, e in [(900, 1100), (3000, 3100), (5000, 5400)]:                # no exon_number
        lines.append(_gtf_line('chr1', 'exon', s + 1, e, '-', 'GENE1', 'NM_11.1'))
    lines.append(_gtf_line('chr1', 'CDS', 901, 5300, '-', 'GENE1', 'NM_11.1'))
    # Same MANE ID also on an alt contig
    lines.append(_gtf_line('chr1_alt', 'exon', 1, 100, '-', 'GENE1', 'NM_10.2', 'tag "MANE Select";'))
    # GENE2 (+): no tags; the longest CDS wins
    lines.append(_gtf_line('chr2', 'exon', 101, 400, '+', 'GENE2', 'NM_20.1'))
    lines.append(_gtf_line('chr2', 'CDS', 151, 300, '+', 'GENE2', 'NM_20.1'))
    lines.append(_gtf_line('chr2', 'exon', 101, 400, '+', 'GENE2', 'NM_21.1'))
    lines.append(_gtf_line('chr2', 'CDS', 121, 390, '+', 'GENE2', 'NM_21.1'))
    lines.append(_gtf_line('chr2', 'stop_codon', 391, 393, '+', 'GENE2', 'NM_21.1'))
    path = tmp_path / 'genes.gtf.gz'
    with gzip.open(path, 'wt') as fh:
        fh.write('#gtf-version 2.2\n' + ''.join(lines))
    return path


@pytest.mark.parametrize('use_grep', [True, False])
def test_read_and_select(gtf, monkeypatch, use_grep):
    if not use_grep:
        original = tx_mod._prefiltered
        monkeypatch.setattr(tx_mod, '_prefiltered', lambda path, patterns: original(path, None))
    found = read_transcripts(gtf, ['GENE1', 'gene2', 'MISSING'])
    assert set(found) == {'GENE1', 'gene2'}

    tx, why = select_transcript(found['GENE1'])
    assert (tx.id, tx.chrom, why) == ('NM_10.2', 'chr1', 'MANE Select')
    assert [n for n, _, _ in tx.ordered_exons()] == [1, 2, 3]
    assert tx.cds_start == 3000 and tx.cds_end == 3100

    other = next(t for t in found['GENE1'] if t.id == 'NM_11.1')
    assert [(n, s) for n, s, _ in other.ordered_exons()] == [(1, 5000), (2, 3000), (3, 900)]

    tx2, why2 = select_transcript(found['gene2'])
    assert (tx2.id, why2) == ('NM_21.1', 'longest CDS')
    assert tx2.cds_end == 393                       # stop codon counted in the CDS


def test_requested_transcript(gtf):
    found = read_transcripts(gtf, ['GENE1'])['GENE1']
    assert select_transcript(found, 'NM_11')[0].id == 'NM_11.1'          # version optional
    assert select_transcript(found, ['NM_99.1', 'NM_11.1'])[0].id == 'NM_11.1'
    with pytest.raises(ValueError, match='not found for GENE1'):
        select_transcript(found, 'NM_99.1')


def test_gff3_is_rejected(tmp_path):
    p = tmp_path / 'x.gff3'
    p.write_text('chr1\tsrc\texon\t1\t10\t.\t+\t.\tID=exon1;Parent=tx1;gene=GENE1\n')
    with pytest.raises(ValueError, match='GFF3'):
        read_transcripts(p, ['GENE1'])


def test_targets_and_overlap(tmp_path):
    bed = tmp_path / 't.bed'
    bed.write_text('chr1\t90\t150\ta\nchr1\t140\t160\tb\nchr1\t500\t520\tc\nchr2\t0\t999\td\n')
    hits = read_targets(bed, {'g': ('chr1', 100, 600), 'none': ('chr3', 0, 10)})
    assert hits == {'g': [(90, 160), (500, 520)], 'none': []}
    assert overlap_fraction(100, 200, hits['g']) == pytest.approx(0.6)


# ---------------------------------------------------------------------------
# End to end on the synthetic BAM (BRCA1: exons [20000,20250) [22000,22150))
# ---------------------------------------------------------------------------

@pytest.fixture
def brca1_gtf(tmp_path):
    chrom, exons = GENES['BRCA1']
    # exon 3 exists in the transcript but not in the capture design (no reads);
    # the CDS ends at 25,050, so padding on exon 3 reaches 10 bp into the 3' UTR
    rows = list(exons) + [(25_000, 25_100)]
    lines = [_gtf_line(chrom, 'exon', s + 1, e, '+', 'BRCA1', 'NM_007294.4',
                       f'tag "MANE Select"; exon_number "{n}";')
             for n, (s, e) in enumerate(rows, 1)]
    lines.append(_gtf_line(chrom, 'CDS', 20_101, 25_050, '+', 'BRCA1', 'NM_007294.4'))
    path = tmp_path / 'brca1.gtf'
    path.write_text(''.join(lines))
    return path


@requires_tools
def test_transcript_coverage(synthetic_dataset, brca1_gtf):
    tx, why = select_transcript(read_transcripts(brca1_gtf, ['BRCA1'])['BRCA1'])
    targets = read_targets(synthetic_dataset['bed'], {'g': (tx.chrom, tx.start, tx.end)})['g']
    gene = load_transcript_coverage(synthetic_dataset['bam'], tx, 'BRCA1', targets=targets,
                                    reason=why, padding=10)
    assert [e.number for e in gene.exons] == [1, 2, 3]
    assert (gene.exons[0].start, gene.exons[0].end) == (20_090, 20_260)   # CDS start + padding
    df = gene.to_frame()
    assert list(df['hgvs_region']) == ['c.-10_150+10', 'c.151-10_300+10', 'c.301-10_*10']
    assert df.loc[2, 'pct_targeted'] == 0 and df.loc[2, 'status'] == 'fail'
    assert df.loc[1, 'pct_targeted'] == pytest.approx(150 / 170 * 100, abs=0.1)
    assert gene.summary()['exons_not_targeted'] == [3]
    assert gene.summary()['transcript'] == 'NM_007294.4'


@requires_tools
@pytest.mark.parametrize('fmt', ['png', 'html'])
def test_cli_single_and_batch(synthetic_dataset, brca1_gtf, tmp_path, fmt):
    bam, bed = str(synthetic_dataset['bam']), str(synthetic_dataset['bed'])
    out = tmp_path / f'b1.{fmt}'
    run = subprocess.run([sys.executable, '-m', 'exscope.cli', 'single', bam, bed, '-g', 'BRCA1',
                          '-o', str(out), '--transcripts', str(brca1_gtf), '--padding', '10'],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert 'NM_007294.4 (MANE Select)' in run.stdout
    assert 'Not in capture design: exons 3' in run.stdout
    table = pd.read_csv(out.with_suffix('.exons.tsv'), sep='\t')
    assert list(table['exon']) == [1, 2, 3]

    # GTF given as the annotation itself: transcript mode without --transcripts
    run = subprocess.run([sys.executable, '-m', 'exscope.cli', 'batch', bam, str(brca1_gtf),
                          '-g', 'BRCA1,NOPE', '-d', str(tmp_path / 'batch'), '--format', fmt,
                          '--no-parallel'], capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    table = pd.read_csv(tmp_path / 'batch' / 'exon_coverage.tsv', sep='\t')
    assert set(table['transcript']) == {'NM_007294.4'}
    assert 'pct_targeted' not in table.columns
    summary = (tmp_path / 'batch' / 'batch_summary.txt').read_text()
    assert '[NM_007294.4]' in summary and 'NOPE' in summary


def test_transcript_flag_needs_gtf(synthetic_dataset, tmp_path):
    run = subprocess.run([sys.executable, '-m', 'exscope.cli', 'single', str(synthetic_dataset['bam']),
                          str(synthetic_dataset['bed']), '-g', 'BRCA1', '-o', str(tmp_path / 'x.png'),
                          '--transcript', 'NM_1'], capture_output=True, text=True)
    assert run.returncode == 1 and '--transcript needs a GTF' in run.stderr
