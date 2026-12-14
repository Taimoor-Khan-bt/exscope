"""samtools integration through BamProcessor (synthetic data, see conftest.py)."""

import subprocess

import pytest

from exscope.core import bam_processor as bp_mod
from exscope.core.bam_processor import BamProcessor
from conftest import requires_tools


@requires_tools
def test_stats_are_parsed(synthetic_dataset):
    stats = BamProcessor(synthetic_dataset['bam'], threads=1).get_stats()
    assert int(stats['reads mapped']) == synthetic_dataset['n_mapped']
    assert int(stats['sequences']) == synthetic_dataset['n_mapped']


@requires_tools
def test_view_region_with_filters(synthetic_dataset):
    proc = BamProcessor(synthetic_dataset['bam'], threads=1)
    everything = proc.view_region('chr17:39900-40200')
    filtered = proc.view_region('chr17:39900-40200', min_quality=20)
    n_all = len([l for l in everything.splitlines() if l])
    n_q20 = len([l for l in filtered.splitlines() if l])
    assert n_all >= 1
    assert n_q20 == n_all - 1            # the single MAPQ-5 read is removed
    assert proc.view_region('chr13:1-100') == ''


def test_missing_samtools_is_reported(tmp_path, monkeypatch):
    bam = tmp_path / 'x.bam'
    bam.touch()

    def no_samtools(*args, **kwargs):
        raise FileNotFoundError('samtools')
    monkeypatch.setattr(bp_mod.subprocess, 'run', no_samtools)
    with pytest.raises(RuntimeError, match='samtools not found'):
        BamProcessor(bam)

    def failing(*args, **kwargs):
        raise subprocess.CalledProcessError(1, 'samtools')
    monkeypatch.setattr(bp_mod.subprocess, 'run', failing)
    with pytest.raises(RuntimeError, match='samtools not found'):
        BamProcessor(bam)
