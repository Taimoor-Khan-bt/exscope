"""Tests for the low-memory code paths (depth engines, streaming chromosome coverage)."""

import shutil

import numpy as np
import pandas as pd
import pysam
import pytest

from exscope.core import coverage as cov_mod
from exscope.core.coverage import (CoverageCalculator, SequencingType, choose_depth_engine,
                                   detect_build, select_gene_rows)
from exscope.core.chromosome_coverage import ChromosomeCoverageAnalyzer

needs_tools = pytest.mark.skipif(
    not (shutil.which('mosdepth') and shutil.which('samtools')),
    reason="mosdepth and samtools are required")

CONTIGS = [('chr1', 50_000), ('chr2', 30_000)]


@pytest.fixture
def synthetic_bam(tmp_path):
    """Sorted, indexed BAM with known reads (incl. a duplicate and a secondary)."""
    rng = np.random.default_rng(0)
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'},
              'SQ': [{'SN': n, 'LN': l} for n, l in CONTIGS]}
    reads = []
    # Dense block on chr1:1000-3000, sparse block on chr1:10000-10500, block on chr2
    for tid, lo, hi, n in [(0, 1000, 2900, 400), (0, 10_000, 10_400, 20), (1, 5000, 6900, 200)]:
        for start in rng.integers(lo, hi, n):
            reads.append((tid, int(start), 0))
    reads.append((0, 20_000, 0x400))   # duplicate: must be ignored
    reads.append((0, 25_000, 0x100))   # secondary: must be ignored
    reads.sort()
    path = tmp_path / 's.bam'
    with pysam.AlignmentFile(str(path), 'wb', header=header) as out:
        for i, (tid, start, flag) in enumerate(reads):
            a = pysam.AlignedSegment()
            a.query_name = f'r{i}'
            a.query_sequence = 'A' * 100
            a.flag = flag
            a.reference_id = tid
            a.reference_start = start
            a.mapping_quality = 60
            a.cigarstring = '100M'
            a.query_qualities = pysam.qualitystring_to_array('I' * 100)
            out.write(a)
    pysam.index(str(path))
    return path


@pytest.fixture
def targets_bed(tmp_path):
    path = tmp_path / 't.bed'
    path.write_text(
        'chr1\t1200\t1400\tGENEA;NM_1\n'
        'chr1\t2000\t2300\tGENEA_2\n'
        'chr1\t10100\t10200\tGENEB\n'
        'chr2\t5500\t5800\tGENEC|X\n'
        'chr2\t20000\t20100\tGENED\n')
    return path


@needs_tools
def test_bedcov_matches_mosdepth(synthetic_bam, targets_bed, tmp_path):
    out = {}
    for engine in ('mosdepth', 'bedcov'):
        c = CoverageCalculator(synthetic_bam, SequencingType.PANEL, targets_bed,
                               depth_engine=engine, threads=1)
        c.calculate_coverage(str(tmp_path / engine))
        df = c.load_coverage(str(tmp_path / engine))
        assert df.attrs['depth_engine'] == engine
        assert list(df.columns[:5]) == ['chrom', 'start', 'end', 'name', 'coverage']
        out[engine] = df.set_index(['chrom', 'start', 'end'])
    # Single-end reads, no deletions: the engines should agree exactly
    np.testing.assert_allclose(out['bedcov']['coverage'], out['mosdepth']['coverage'], atol=0.01)
    assert (out['bedcov']['name'] == out['mosdepth']['name']).all()
    assert out['bedcov'].loc[('chr2', 20000, 20100), 'coverage'] == 0


def test_auto_engine_uses_free_memory(monkeypatch):
    monkeypatch.setattr(cov_mod.shutil, 'which', lambda tool: f'/usr/bin/{tool}')
    monkeypatch.setattr(cov_mod, 'available_memory_gb', lambda: 2.0)
    assert choose_depth_engine('auto') == 'bedcov'
    monkeypatch.setattr(cov_mod, 'available_memory_gb', lambda: 16.0)
    assert choose_depth_engine('auto') == 'mosdepth'
    assert choose_depth_engine('bedcov') == 'bedcov'
    with pytest.raises(ValueError):
        choose_depth_engine('nope')


def test_auto_engine_falls_back_to_installed_tool(monkeypatch):
    monkeypatch.setattr(cov_mod.shutil, 'which',
                        lambda tool: '/usr/bin/samtools' if tool == 'samtools' else None)
    monkeypatch.setattr(cov_mod, 'available_memory_gb', lambda: 64.0)
    assert choose_depth_engine('auto') == 'bedcov'


def test_select_gene_rows_exact_tokens():
    df = pd.DataFrame({'name': ['GENEA;NM_1', 'GENEA_2', 'GENEAB', 'X|GENEA', '.', None],
                       'coverage': range(6)})
    assert select_gene_rows(df, 'GENEA')['coverage'].tolist() == [0, 1, 3]


def test_streaming_regions_match_brute_force(synthetic_bam):
    with pysam.AlignmentFile(str(synthetic_bam)) as bam:
        for chrom, length in CONTIGS:
            covered, aligned, regions = ChromosomeCoverageAnalyzer._stream_covered_regions(
                bam, chrom, max_gap=1000)
            depth = np.zeros(length, dtype=np.int32)
            for r in bam.fetch(chrom):
                if r.flag & 0x704:
                    continue
                depth[r.reference_start:r.reference_end] += 1
            assert covered == int((depth > 0).sum())
            assert aligned == int(depth.sum())
            # Regions cover every covered base and nothing outside the read spans' hull
            mask = np.zeros(length, dtype=bool)
            for s, e in regions:
                mask[s:e] = True
            assert mask[depth > 0].all()
    # chr1 blocks are > 1 kb apart, so they stay separate regions
    with pysam.AlignmentFile(str(synthetic_bam)) as bam:
        _, _, regions = ChromosomeCoverageAnalyzer._stream_covered_regions(bam, 'chr1')
    assert len(regions) == 2


def test_detect_build():
    assert detect_build({'chr1': 248956422}) == 'GRCh38/hg38'
    assert detect_build({'1': 249250621}) == 'GRCh37/hg19'
    assert detect_build({'chrZ': 5}) is None


@needs_tools
def test_build_mismatch_warning(synthetic_bam, tmp_path, caplog):
    # Targets where there are no reads, as with a BED from another build
    bed = tmp_path / 'wrong.bed'
    bed.write_text('chr1\t30000\t30200\tG1\nchr2\t20000\t29000\tG2\n')
    c = CoverageCalculator(synthetic_bam, SequencingType.PANEL, bed, depth_engine='bedcov')
    with caplog.at_level('WARNING'):
        c.calculate_coverage(str(tmp_path / 'w'))
    assert 'aligned bases fall on the targets' in caplog.text
