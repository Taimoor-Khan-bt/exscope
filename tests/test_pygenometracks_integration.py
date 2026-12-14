"""pyGenomeTracks 'tracks' view (synthetic data, see conftest.py)."""

from exscope.core.coverage import CoverageCalculator, SequencingType
from exscope.visualizers.genomics_track import GenomeVisualizer, GenomicRegion
from conftest import GENES, requires_tools


@requires_tools
def test_tracks_plot(synthetic_dataset, tmp_path):
    calc = CoverageCalculator(synthetic_dataset['bam'], SequencingType.PANEL,
                              synthetic_dataset['bed'], threads=1)
    prefix = str(tmp_path / 'cov')
    calc.calculate_coverage(prefix)

    chrom, exons = GENES['BRCA2']
    region = GenomicRegion(chrom=chrom, start=exons[0][0] - 500, end=exons[-1][1] + 500)
    vis = GenomeVisualizer(dpi=60)
    vis.add_coverage_track(f'{prefix}.regions.bed.gz', title='Coverage')
    vis.add_coverage_track(synthetic_dataset['bed'], title='Targets', color='#1F78B4')
    out = tmp_path / 'brca2_tracks.png'
    vis.plot(region=region, output=out, width=20, height_per_track=2)
    assert out.exists() and out.stat().st_size > 2000
