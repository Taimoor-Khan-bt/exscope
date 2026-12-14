"""Tests for PoN-based CNV calling (exscope.core.cnv)."""

import numpy as np
import pandas as pd
import pytest

from exscope.core.cnv import CNVReferenceBuilder, CNVProcessor, CNVSegmenter


N = 60


@pytest.fixture
def targets():
    return pd.DataFrame({
        'chrom': ['chr1'] * 30 + ['chr2'] * 30,
        'start': np.arange(N) * 1000,
        'end': np.arange(N) * 1000 + 200,
        'name': [f'G{i}' for i in range(N)],
    })


@pytest.fixture
def capture():
    # Per-target capture efficiency, shared by all samples
    return np.random.default_rng(0).uniform(0.5, 1.5, N)


def _sample(targets, capture, depth, rng, cn=None):
    df = targets.copy()
    cn = np.full(N, 2.0) if cn is None else cn
    df['coverage'] = depth * capture * (cn / 2) * rng.normal(1, 0.03, N)
    return df


@pytest.fixture
def reference(tmp_path, targets, capture):
    rng = np.random.default_rng(1)
    normals = [_sample(targets, capture, d, rng) for d in (80, 120, 100, 150, 60)]
    builder = CNVReferenceBuilder('unused.bed', tmp_path / 'ref.cnn')
    ref = builder.build_from_coverages(normals)
    path = tmp_path / 'ref.cnn'
    ref.to_csv(path, sep='\t', index=False)
    return path


def test_depth_does_not_shift_log2(reference, targets, capture):
    """A deeper-sequenced normal sample must centre on 0, not +1."""
    s = _sample(targets, capture, 400, np.random.default_rng(2))
    r = CNVProcessor(reference).calculate_log2_ratios(s)
    assert abs(np.nanmedian(r['log2_ratio'])) < 0.05
    assert np.nanmax(np.abs(r['log2_ratio'])) < 0.3


def test_het_deletion_detected(reference, targets, capture):
    cn = np.full(N, 2.0)
    cn[5:15] = 1
    s = _sample(targets, capture, 250, np.random.default_rng(3), cn)
    r = CNVProcessor(reference).calculate_log2_ratios(s)
    assert r['log2_ratio'][5:15].mean() == pytest.approx(-1.0, abs=0.15)

    segs = CNVSegmenter().segment(r)
    loss = segs[segs['log2'] < -0.6]
    assert len(loss) == 1
    assert loss.iloc[0]['num_targets'] == 10
    assert loss.iloc[0]['start'] == 5000


def test_row_order_independent(reference, targets, capture):
    s = _sample(targets, capture, 100, np.random.default_rng(4))
    a = CNVProcessor(reference).calculate_log2_ratios(s).set_index('name')['log2_ratio']
    b = CNVProcessor(reference).calculate_log2_ratios(
        s.iloc[::-1].reset_index(drop=True)).set_index('name')['log2_ratio']
    pd.testing.assert_series_equal(a.sort_index(), b.sort_index())


def test_zero_depth_targets_masked(tmp_path, targets, capture):
    rng = np.random.default_rng(5)
    normals = [_sample(targets, capture, 100, rng) for _ in range(3)]
    for n in normals:
        n.loc[0, 'coverage'] = 0
    ref = CNVReferenceBuilder('x.bed', tmp_path / 'r.cnn').build_from_coverages(normals)
    assert not ref.loc[0, 'reliable']
    path = tmp_path / 'r.cnn'
    ref.to_csv(path, sep='\t', index=False)

    s = _sample(targets, capture, 100, rng)
    r = CNVProcessor(path).calculate_log2_ratios(s)
    assert np.isnan(r.loc[0, 'log2_ratio'])
    assert CNVSegmenter().segment(r)['log2'].notna().all()


def test_all_zero_reference_rejected(tmp_path, targets):
    ref = targets.copy()
    ref['log2_reference'] = np.log2(0.001)  # legacy file from a zero-depth run
    ref['spread'] = 0.0
    path = tmp_path / 'legacy.cnn'
    ref.to_csv(path, sep='\t', index=False)
    with pytest.raises(ValueError, match='no reliable targets'):
        CNVProcessor(path)


def test_segmenter_min_length_edge():
    """A change in the last `min_segments` targets must still be findable."""
    seg = CNVSegmenter(min_segments=2)
    vals = np.array([0.0] * 8 + [-1.0, -1.0])
    assert seg._find_change_points(vals) == [8]
