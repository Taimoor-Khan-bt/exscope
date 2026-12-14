"""Tests for the exon-centric coverage view."""

import numpy as np
import pandas as pd
import pysam
import pytest

from exscope.core.annotations import AnnotationProcessor
from exscope.core.batch_processor import BatchProcessor
from exscope.core.exon_coverage import (Exon, GeneCoverage, STATUS_FAIL, STATUS_PARTIAL,
                                        STATUS_PASS, attach_log2, build_exons,
                                        load_gene_coverage, read_exon_depth)
from exscope.visualizers import exon_view


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture
def bam(tmp_path):
    """chr1 at exactly 30x over [1000,1100), [1150,1300) and [2000,2200); 0x elsewhere.

    1 bp reads make the depth exact (no tapering at block edges).
    """
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'chr1', 'LN': 10_000}]}
    starts = [p for lo, hi in [(1000, 1100), (1150, 1300), (2000, 2200)]
              for p in range(lo, hi) for _ in range(30)]
    path = tmp_path / 'g.bam'
    with pysam.AlignmentFile(str(path), 'wb', header=header) as out:
        for i, s in enumerate(starts):
            a = pysam.AlignedSegment()
            a.query_name, a.flag, a.reference_id, a.reference_start = f'r{i}', 0, 0, s
            a.mapping_quality, a.cigarstring = 60, '1M'
            a.query_sequence = 'C'
            a.query_qualities = pysam.qualitystring_to_array('#')  # low BQ still counted
            out.write(a)
    pysam.index(str(path))
    return path


@pytest.fixture
def bed(tmp_path):
    path = tmp_path / 'targets.bed'
    path.write_text('chr1\t1000\t1300\tGENEA;NM_1\n'
                    'chr1\t1250\t1300\tGENEA_2\n'      # overlaps the first: merged
                    'chr1\t1600\t1601\tGENEA;ClinID\n'  # 1 bp site: dropped
                    'chr1\t2000\t2200\tGENEA\n'
                    'chr1\t3000\t3100\tGENEA\n'
                    'chr1\t5000\t5100\tOTHER\n')
    return path


def _gene(depths, strand='+', log2=None, spread=None, min_depth=20):
    exons, pos = [], 0
    for i, d in enumerate(depths):
        d = np.asarray(d, dtype=np.float32)
        exons.append(Exon(i + 1, 'chr1', pos, pos + d.size, depth=d,
                          log2_ratio=None if log2 is None else log2[i],
                          log2_spread=None if spread is None else spread[i]))
        pos += d.size + 500
    return GeneCoverage('G', 's', 'chr1', strand, exons, min_depth=min_depth)


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

def test_build_exons_merges_and_drops_short():
    chrom, strand, exons = build_exons([('chr1', 100, 200, '+'), ('chr1', 150, 260, '+'),
                                        ('chr1', 500, 501, '+'), ('chr1', 900, 950, '+')])
    assert (chrom, strand) == ('chr1', '+')
    assert [(e.number, e.start, e.end) for e in exons] == [(1, 100, 260), (2, 900, 950)]


def test_build_exons_minus_strand_numbered_5_to_3():
    _, strand, exons = build_exons([('chr1', 100, 200, '-'), ('chr1', 400, 500, '-')])
    assert strand == '-'
    assert [(e.number, e.start) for e in exons] == [(1, 400), (2, 100)]


def test_build_exons_picks_main_contig():
    chrom, _, exons = build_exons([('chrX', 0, 500), ('chrY', 0, 100)])
    assert chrom == 'chrX' and len(exons) == 1


def test_status_and_low_intervals():
    g = _gene([[30] * 10, [30] * 8 + [5, 5], [0] * 10])
    assert [e.status(20) for e in g.exons] == [STATUS_PASS, STATUS_PARTIAL, STATUS_FAIL]
    table = g.to_frame()
    assert table.loc[1, 'low_intervals'] == f"{g.exons[1].start + 9}-{g.exons[1].start + 10}"
    assert table.loc[1, 'bases_below'] == 2
    assert table['pct_ge_20x'].tolist() == [100.0, 80.0, 0.0]
    s = g.summary()
    assert (s['exons_pass'], s['exons_partial'], s['exons_fail']) == (1, 1, 1)


def test_read_exon_depth_from_bam(bam):
    exons = [Exon(1, 'chr1', 1000, 1300), Exon(2, 'chr1', 3000, 3100)]
    read_exon_depth(bam, exons)
    d = exons[0].depth
    assert d.size == 300
    assert (d[:100] == 30).all() and (d[100:150] == 0).all() and (d[150:] == 30).all()
    assert exons[1].depth.max() == 0


def test_read_exon_depth_unknown_contig(bam):
    with pytest.raises(ValueError, match='not in'):
        read_exon_depth(bam, [Exon(1, 'chr9', 0, 10)])


def test_attach_log2_length_weighted():
    g = _gene([[30] * 100, [30] * 100])
    e1, e2 = g.exons
    log2_df = pd.DataFrame({'chrom': 'chr1',
                            'start': [e1.start, e1.start + 50, e2.start],
                            'end': [e1.start + 50, e1.end, e2.end],
                            'log2_ratio': [-1.0, 0.0, np.nan]})
    ref = log2_df[['chrom', 'start', 'end']].assign(spread=[0.1, 0.3, 0.2])
    attach_log2(g, log2_df, ref)
    assert e1.log2_ratio == pytest.approx(-0.5)
    assert e1.log2_spread == pytest.approx(0.2)
    assert e2.log2_ratio is None          # NaN target ignored
    assert g.has_log2


def test_gtf_regions_are_zero_based():
    """gffutils is 1-based; BED intervals must start one base earlier."""
    feature = type('F', (), dict(chrom='chr1', start=100, end=200, name='exon', score='.',
                                 strand='+', fields=['chr1', 't', 'exon']))()
    iv = AnnotationProcessor._gtf_to_bed_converter(feature)
    assert (iv.start, iv.end) == (99, 200)


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('suffix', ['png', 'svg', 'pdf', 'html'])
def test_render_formats(tmp_path, suffix):
    g = _gene([[30] * 50, [10] * 50, [0] * 30], log2=[0.0, -1.0, -3.0], spread=[0.1, 0.1, 0.1])
    out = exon_view.render(g, tmp_path / f'g.{suffix}')
    assert out.exists() and out.stat().st_size > 1000
    if suffix == 'html':
        html = out.read_text()
        assert 'Exon 2' in html and '1 copy' in html
        assert (tmp_path / 'plotly.min.js').exists()   # shared, offline-capable


def test_render_rejects_unknown_format(tmp_path):
    with pytest.raises(ValueError, match='Unsupported'):
        exon_view.render(_gene([[30] * 10]), tmp_path / 'g.txt')


def test_minus_strand_depth_is_reversed():
    g = _gene([np.arange(10)], strand='-')
    assert exon_view._display_depth(g, g.exons[0])[0] == 9


def test_many_exons_render(tmp_path):
    """Crowded genes (e.g. 79 exons) must still render without overlapping errors."""
    g = _gene([[30] * 40] * 79)
    assert exon_view.render(g, tmp_path / 'dmd.png').exists()


# ---------------------------------------------------------------------------
# End to end
# ---------------------------------------------------------------------------

def test_load_gene_coverage_from_bed(bam, bed):
    ap = AnnotationProcessor(bed)
    g = load_gene_coverage(bam, ap.get_gene_regions('GENEA'), 'GENEA', label='Target')
    assert [(e.start, e.end) for e in g.exons] == [(1000, 1300), (2000, 2200), (3000, 3100)]
    assert [e.status(20) for e in g.exons] == [STATUS_PARTIAL, STATUS_PASS, STATUS_FAIL]


def test_batch_exon_view(bam, bed, tmp_path):
    out = tmp_path / 'batch'
    bp = BatchProcessor(bam, bed, out, threads=1, output_format='svg')
    results = bp.process_genes(['GENEA', 'OTHER', 'MISSING'], parallel=False)
    status = {r['gene']: r['status'] for r in results}
    assert status == {'GENEA': 'success', 'OTHER': 'success', 'MISSING': 'failed'}
    assert (out / 'GENEA_exons.svg').exists()
    table = pd.read_csv(out / 'exon_coverage.tsv', sep='\t')
    assert table['gene'].tolist() == ['GENEA'] * 3 + ['OTHER']
    assert table.loc[table.gene == 'OTHER', 'status'].item() == 'fail'
