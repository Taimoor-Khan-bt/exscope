"""Batch processing, both views (synthetic data, see conftest.py)."""

import pandas as pd
import pytest

from exscope.core.batch_processor import BatchProcessor
from conftest import requires_tools


@requires_tools
@pytest.mark.parametrize('view,parallel', [('exon', False), ('exon', True),
                                           ('tracks', False), ('tracks', True)])
def test_batch(synthetic_dataset, tmp_path, view, parallel):
    out = tmp_path / view
    proc = BatchProcessor(synthetic_dataset['bam'], synthetic_dataset['bed'], out,
                          threads=2, dpi=60, view=view, plot_workers=2 if parallel else None)
    results = proc.process_genes(['BRCA1', 'BRCA2', 'MISSING'], parallel=parallel)
    proc.generate_summary_report(results)

    by_gene = {r['gene']: r for r in results}
    assert by_gene['MISSING']['status'] == 'failed'
    for gene in ('BRCA1', 'BRCA2'):
        assert by_gene[gene]['status'] == 'success', by_gene[gene]
        assert by_gene[gene]['mean_coverage'] > 10
        assert (out / by_gene[gene]['output'].split('/')[-1]).exists()

    summary = (out / 'batch_summary.txt').read_text()
    assert 'Successful: 2' in summary and 'Failed: 1' in summary
    if view == 'exon':
        table = pd.read_csv(out / 'exon_coverage.tsv', sep='\t')
        assert set(table['gene']) == {'BRCA1', 'BRCA2'}
        assert len(table) == 5
