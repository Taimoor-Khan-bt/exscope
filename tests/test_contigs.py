"""Files that name chromosomes 'chr17' and '17' must work together.

Each test compares a mixed-naming run with the same run on matching names.
"""

import subprocess
import sys

import pandas as pd
import pysam
import pytest

from exscope.core.batch_processor import BatchProcessor
from exscope.core.chromosome_coverage import ChromosomeCoverageAnalyzer
from exscope.core.cnv import CNVProcessor, CNVReferenceBuilder
from exscope.core.contigs import contig_map, resolve_contig
from exscope.core.coverage import CoverageCalculator, SequencingType
from exscope.core.exon_coverage import attach_log2, load_gene_coverage
from exscope.core.transcripts import read_targets
from conftest import GENES, requires_tools


def test_resolve_contig():
    assert resolve_contig('chrX', ['1', 'X']) == 'X'
    assert resolve_contig('X', ['chr1', 'chrX']) == 'chrX'
    assert resolve_contig('chrM', ['1', 'MT']) == 'MT'
    assert resolve_contig('chr1', ['1', 'chr1']) == 'chr1'           # exact match wins
    assert resolve_contig('Chr1', ['1', 'chr1']) is None             # ambiguous: no guess
    assert resolve_contig('chr1', ['chr10', 'chr1_KI270706v1_random']) is None
    assert contig_map(['chr1', 'chr99'], ['1', '2']) == {'chr1': '1'}


@pytest.fixture(scope='module')
def plain(synthetic_dataset, tmp_path_factory):
    """The synthetic BAM and BED with 'chr' stripped from every name."""
    root = tmp_path_factory.mktemp('plain')
    bam = root / 'sample.bam'
    with pysam.AlignmentFile(str(synthetic_dataset['bam'])) as src:
        header = src.header.to_dict()
        for sq in header['SQ']:
            sq['SN'] = sq['SN'][3:]
        with pysam.AlignmentFile(str(bam), 'wb', header=header) as out:
            for read in src:
                out.write(read)
    pysam.index(str(bam))
    bed = root / 'targets.bed'
    bed.write_text(synthetic_dataset['bed'].read_text().replace('chr', ''))
    return {'bam': bam, 'bed': bed}


def _mix(synthetic_dataset, plain, bam_is_plain):
    """(matching BAM, other-named BAM, BED)"""
    if bam_is_plain:
        return synthetic_dataset['bam'], plain['bam'], synthetic_dataset['bed']
    return plain['bam'], synthetic_dataset['bam'], plain['bed']


@requires_tools
@pytest.mark.parametrize('bam_is_plain', [True, False])
@pytest.mark.parametrize('engine', ['mosdepth', 'bedcov'])
def test_target_depth(synthetic_dataset, plain, tmp_path, engine, bam_is_plain):
    same, other, bed = _mix(synthetic_dataset, plain, bam_is_plain)
    tables = []
    for i, bam in enumerate((same, other)):
        calc = CoverageCalculator(bam, SequencingType.PANEL, bed, threads=1, depth_engine=engine)
        calc.calculate_coverage(str(tmp_path / f'c{i}'))
        tables.append(calc.load_coverage(str(tmp_path / f'c{i}')))
    assert tables[0]['coverage'].max() > 10
    pd.testing.assert_frame_equal(tables[0], tables[1])              # BED's names are kept

    # The rewritten file must have a valid index, and no stale one from mosdepth
    assert not (tmp_path / 'c1.regions.bed.gz.csi').exists()
    chrom, exons = GENES['BRCA1']
    name = chrom if bam_is_plain else chrom[3:]
    with pysam.TabixFile(str(tmp_path / 'c1.regions.bed.gz')) as t:
        assert len(list(t.fetch(name, exons[0][0], exons[0][1]))) == 1


@requires_tools
@pytest.mark.parametrize('bam_is_plain', [True, False])
def test_exon_depth(synthetic_dataset, plain, bam_is_plain):
    same, other, _ = _mix(synthetic_dataset, plain, bam_is_plain)
    chrom, exons = GENES['BRCA2']
    ivs = [(chrom if bam_is_plain else chrom[3:], s, e) for s, e in exons]
    a, b = (load_gene_coverage(bam, ivs, 'BRCA2') for bam in (same, other))
    assert a.summary()['mean_depth'] > 10
    pd.testing.assert_frame_equal(a.to_frame(), b.to_frame())


def test_unknown_contig_is_still_an_error(synthetic_dataset):
    with pytest.raises(ValueError, match='chr99 is not in'):
        load_gene_coverage(synthetic_dataset['bam'], [('chr99', 100, 200)], 'X')


def test_targets(plain):
    _, exons = GENES['BRCA1']
    hits = read_targets(plain['bed'], {'g': ('chr17', exons[0][0], exons[-1][1])})['g']
    assert hits == exons


@requires_tools
def test_pool_of_normals_with_other_naming(synthetic_dataset, plain, tmp_path):
    ref = CNVReferenceBuilder(plain['bed'], tmp_path / 'ref.cnn', threads=1,
                              depth_engine='bedcov').build_reference([synthetic_dataset['bam']])
    assert not list(tmp_path.glob('.tmp_*'))                         # temporary files cleaned up
    calc = CoverageCalculator(synthetic_dataset['bam'], SequencingType.PANEL,
                              synthetic_dataset['bed'], threads=1, depth_engine='bedcov')
    calc.calculate_coverage(str(tmp_path / 'c'))
    cnv = CNVProcessor(ref)
    log2 = cnv.calculate_log2_ratios(calc.load_coverage(str(tmp_path / 'c')))
    _, exons = GENES['BRCA1']
    gene = load_gene_coverage(synthetic_dataset['bam'], [('17', s, e) for s, e in exons], 'BRCA1')
    attach_log2(gene, log2, cnv.ref_data)
    assert [e.log2_ratio for e in gene.exons] == pytest.approx([0, 0], abs=1e-6)
    assert all(e.log2_spread is not None for e in gene.exons)


@requires_tools
@pytest.mark.parametrize('view', ['exon', 'tracks'])
def test_batch(synthetic_dataset, plain, tmp_path, view):
    proc = BatchProcessor(plain['bam'], synthetic_dataset['bed'], tmp_path, dpi=50, view=view)
    results = proc.process_genes(['BRCA1', 'BRCA2'], parallel=False)
    assert all(r['status'] == 'success' and r['mean_coverage'] > 10 for r in results), results


@requires_tools
def test_chromosome_coverage(synthetic_dataset, plain, tmp_path):
    out = []
    for i, bam in enumerate((synthetic_dataset['bam'], plain['bam'])):
        path = ChromosomeCoverageAnalyzer(bam).calculate_chromosome_coverage(str(tmp_path / f's{i}'))
        out.append(pd.read_csv(path, sep='\t'))
    assert out[1].loc[out[1]['chrom'] == 'chr17', 'bases'].item() > 0
    pd.testing.assert_frame_equal(out[0], out[1])


@requires_tools
def test_chromosome_coverage_rejects_unknown_contigs(tmp_path):
    bam = tmp_path / 'odd.bam'
    with pysam.AlignmentFile(str(bam), 'wb', header={'HD': {'VN': '1.6', 'SO': 'coordinate'},
                                                     'SQ': [{'SN': 'NC_000001.11', 'LN': 1000}]}):
        pass
    pysam.index(str(bam))
    with pytest.raises(Exception, match='NC_000001.11'):
        ChromosomeCoverageAnalyzer(bam).calculate_chromosome_coverage(str(tmp_path / 's'))


@requires_tools
@pytest.mark.parametrize('name', ['17', 'chr17'])
def test_cli_chromosome(synthetic_dataset, plain, tmp_path, name):
    out = tmp_path / 'c.png'
    run = subprocess.run([sys.executable, '-m', 'exscope.cli', 'chromosome', str(plain['bam']),
                          str(synthetic_dataset['bed']), '-c', name, '-o', str(out), '--dpi', '40'],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert out.stat().st_size > 1000
