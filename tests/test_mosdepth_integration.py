"""Per-target depth with both engines (synthetic data, see conftest.py)."""

import pytest

from exscope.core.coverage import CoverageCalculator, SequencingType
from conftest import DEPTH, GENES, requires_tools


@requires_tools
@pytest.mark.parametrize('engine', ['mosdepth', 'bedcov'])
def test_target_coverage(synthetic_dataset, tmp_path, engine):
    calc = CoverageCalculator(synthetic_dataset['bam'], SequencingType.PANEL,
                              synthetic_dataset['bed'], threads=1, depth_engine=engine)
    stats = calc.calculate_coverage(str(tmp_path / 'cov'), min_coverage=20)
    df = calc.load_coverage(str(tmp_path / 'cov'))

    n_targets = sum(len(exons) for _, exons in GENES.values()) + 1
    assert len(df) == n_targets
    assert stats['target_bases'] == int((df['end'] - df['start']).sum())

    brca1 = calc.get_gene_coverage(str(tmp_path / 'cov'), 'BRCA1')
    assert len(brca1) == len(GENES['BRCA1'][1])
    assert brca1['coverage'].mean() == pytest.approx(DEPTH, rel=0.35)
    assert df.loc[df['name'] == 'NOREADS', 'coverage'].item() == 0

    with pytest.raises(ValueError, match='No coverage data'):
        calc.get_gene_coverage(str(tmp_path / 'cov'), 'NOT_A_GENE')
