"""Copy Number Variation (CNV) analysis using Pool of Normals (PoN).

This module implements the scientifically validated Log2 Ratio approach for
detecting deletions and gains in WES/targeted panel data.

Normalisation follows the CNVkit approach:
  * each sample's per-target depth is divided by that sample's median target
    depth, so library size / sequencing depth cancels out;
  * the reference stores the median of these normalised log2 depths across
    normal samples, plus their spread;
  * targets with too little depth in the reference are flagged unreliable
    and excluded from ratios (they would otherwise produce huge spurious
    gains/losses);
  * sample and reference are joined on genomic coordinates, never on row
    order.
"""

import logging
from pathlib import Path
import pandas as pd
import numpy as np
from typing import List, Union, Optional

from exscope.core.contigs import contig_map
from exscope.core.coverage import CoverageCalculator, SequencingType, choose_depth_engine

COORD_COLS = ['chrom', 'start', 'end']
PSEUDOCOUNT = 1e-3
# Targets whose median raw depth across normals is below this are unreliable
DEFAULT_MIN_REF_DEPTH = 5.0


def _median_normalised_log2(coverage: np.ndarray) -> np.ndarray:
    """log2 of depth divided by the sample's median depth over covered targets."""
    coverage = np.asarray(coverage, dtype=float)
    covered = coverage[coverage > 0]
    if covered.size == 0:
        raise ValueError("Sample has zero coverage on all targets "
                         "(check BAM/BED chromosome naming).")
    return np.log2(coverage / np.median(covered) + PSEUDOCOUNT)


class CNVReferenceBuilder:
    """Builder for a Pool of Normals (PoN) reference."""

    def __init__(self, target_bed: Union[str, Path],
                 output_path: Union[str, Path],
                 threads: int = 4,
                 min_ref_depth: float = DEFAULT_MIN_REF_DEPTH,
                 depth_engine: str = 'auto'):
        """Initialize PoN builder.

        Args:
            target_bed: BED file with target regions (exons)
            output_path: Path to save the reference (.cnn)
            threads: Number of threads to use
            min_ref_depth: Minimum median raw depth for a target to be usable
            depth_engine: Depth backend; test samples must use the same one
        """
        self.target_bed = Path(target_bed)
        self.output_path = Path(output_path)
        self.threads = threads
        self.min_ref_depth = min_ref_depth
        # Resolve once so every normal uses the same engine
        self.depth_engine = choose_depth_engine(depth_engine)

    def build_reference(self, bam_files: List[Union[str, Path]],
                        reference_fasta: Optional[Union[str, Path]] = None) -> Path:
        """Build reference from multiple normal samples.

        Args:
            bam_files: List of paths to known normal BAM/CRAM files
            reference_fasta: Optional reference genome (required for CRAM)

        Returns:
            Path to the generated reference file
        """
        if not bam_files:
            raise ValueError("At least one normal sample is required to build a reference.")
        if len(bam_files) < 3:
            logging.warning(f"Only {len(bam_files)} normal sample(s): the reference will be "
                            "noisy. 10+ normals are recommended.")

        logging.info(f"Building Pool of Normals from {len(bam_files)} samples")

        sample_coverages = []
        for i, bam_path in enumerate(bam_files):
            bam_path = Path(bam_path)
            logging.info(f"  Processing normal sample: {bam_path.stem}")

            calc = CoverageCalculator(
                bam_path=bam_path,
                seq_type=SequencingType.PANEL,
                target_regions=self.target_bed,
                reference=reference_fasta,
                threads=self.threads,
                depth_engine=self.depth_engine
            )

            # Index in the prefix avoids collisions between same-named BAMs
            temp_prefix = str(self.output_path.parent / f".tmp_{i}_{bam_path.stem}_pon")
            try:
                calc.calculate_coverage(temp_prefix)
                sample_coverages.append(calc.load_coverage(temp_prefix))
            finally:
                self._cleanup_temp(temp_prefix)

        ref_df = self.build_from_coverages(sample_coverages)
        ref_df.to_csv(self.output_path, sep='\t', index=False)
        logging.info(f"Reference Pool of Normals saved to: {self.output_path} "
                     f"({int(ref_df['reliable'].sum())}/{len(ref_df)} targets reliable)")
        return self.output_path

    def build_from_coverages(self, coverages: List[pd.DataFrame]) -> pd.DataFrame:
        """Aggregate per-sample coverage tables into a reference table.

        Each DataFrame needs chrom, start, end, coverage (and optionally name).
        Rows are aligned on coordinates, not order.
        """
        if not coverages:
            raise ValueError("No coverage tables supplied.")

        base = coverages[0]
        keep = COORD_COLS + (['name'] if 'name' in base.columns else [])
        merged = base[keep].drop_duplicates(COORD_COLS).copy()

        raw_cols, norm_cols = [], []
        for i, df in enumerate(coverages):
            df = df.drop_duplicates(COORD_COLS)
            sub = df[COORD_COLS].copy()
            sub[f'raw_{i}'] = df['coverage'].values
            sub[f'norm_{i}'] = _median_normalised_log2(df['coverage'].values)
            before = len(merged)
            merged = merged.merge(sub, on=COORD_COLS, how='inner')
            if len(merged) != before:
                logging.warning(f"Sample {i}: {before - len(merged)} targets not shared "
                                "with other normals were dropped.")
            raw_cols.append(f'raw_{i}')
            norm_cols.append(f'norm_{i}')

        norm = merged[norm_cols].to_numpy()
        raw = merged[raw_cols].to_numpy()

        ref_df = merged[keep].copy()
        ref_df['log2_reference'] = np.median(norm, axis=1)
        ref_df['spread'] = np.std(norm, axis=1)  # noise in log2 space
        ref_df['median_depth'] = np.median(raw, axis=1)
        ref_df['reliable'] = ref_df['median_depth'] >= self.min_ref_depth
        engines = {df.attrs.get('depth_engine') for df in coverages} - {None}
        if len(engines) > 1:
            raise ValueError(f"Normals were computed with different depth engines: {engines}")
        ref_df['depth_engine'] = engines.pop() if engines else 'unknown'
        return ref_df.reset_index(drop=True)

    @staticmethod
    def _cleanup_temp(prefix: str):
        """Remove temporary mosdepth files."""
        for suffix in ['.regions.bed.gz', '.regions.bed.gz.csi', '.regions.bed.gz.tbi',
                       '.thresholds.bed.gz', '.thresholds.bed.gz.csi',
                       '.mosdepth.global.dist.txt', '.mosdepth.region.dist.txt',
                       '.mosdepth.summary.txt', '.per-base.bed.gz', '.per-base.bed.gz.csi']:
            p = Path(f"{prefix}{suffix}")
            if p.exists():
                p.unlink()


class CNVProcessor:
    """Processor for calculating Log2 Ratios against a reference."""

    def __init__(self, reference_path: Union[str, Path]):
        """Initialize with a PoN reference."""
        self.reference_path = Path(reference_path)
        if not self.reference_path.exists():
            raise FileNotFoundError(f"PoN reference not found: {self.reference_path}")
        self.ref_data = pd.read_csv(self.reference_path, sep='\t')

        missing = set(COORD_COLS + ['log2_reference']) - set(self.ref_data.columns)
        if missing:
            raise ValueError(f"Reference {self.reference_path} missing columns: {missing}")

        if 'reliable' not in self.ref_data.columns:
            # Reference built by an older version (raw, un-normalised depths)
            logging.warning("Reference lacks normalisation metadata (built by an older "
                            "exscope). Rebuild it with `exscope reference` for correct ratios.")
            # Old files stored log2(raw median depth); re-centre and mask near-zero targets
            raw_depth = 2 ** self.ref_data['log2_reference']
            self.ref_data['reliable'] = raw_depth >= DEFAULT_MIN_REF_DEPTH
            rel = self.ref_data['reliable']
            if rel.any():
                self.ref_data['log2_reference'] -= np.median(self.ref_data.loc[rel, 'log2_reference'])

        n_ok = int(self.ref_data['reliable'].sum())
        if n_ok == 0:
            raise ValueError(f"Reference {self.reference_path} has no reliable targets "
                             "(all normals had ~zero depth - check BAM/BED chromosome naming).")

    def calculate_log2_ratios(self, sample_coverage_df: pd.DataFrame) -> pd.DataFrame:
        """Calculate Log2 Ratios for a sample.

        log2R = log2(depth / sample_median) - log2_reference, then median-centred
        over reliable targets. Targets unreliable in the reference get NaN.
        Rows are matched to the reference on chrom/start/end.
        """
        sample_engine = sample_coverage_df.attrs.get('depth_engine')
        if 'depth_engine' in self.ref_data.columns and sample_engine:
            ref_engine = str(self.ref_data['depth_engine'].iloc[0])
            if ref_engine not in ('unknown', sample_engine):
                logging.warning(f"Reference was built with '{ref_engine}' but this sample used "
                                f"'{sample_engine}'; ratios may be biased by ~1-2%. "
                                f"Use --depth-engine {ref_engine}.")

        # The reference may come from a BED with the other naming style ('X' vs 'chrX')
        renames = contig_map(self.ref_data['chrom'].astype(str).unique(),
                             sample_coverage_df['chrom'].astype(str).unique())
        self.ref_data['chrom'] = self.ref_data['chrom'].astype(str).replace(renames)
        sample_coverage_df = sample_coverage_df.astype({'chrom': str})

        ref_cols = COORD_COLS + ['log2_reference', 'reliable']
        result_df = sample_coverage_df.merge(
            self.ref_data[ref_cols], on=COORD_COLS, how='inner'
        )
        if result_df.empty:
            raise ValueError("No sample regions overlap the reference "
                             "(different target BED or chromosome naming?).")
        n_lost = len(sample_coverage_df) - len(result_df)
        if n_lost:
            logging.warning(f"{n_lost} sample regions not present in the reference were skipped.")

        sample_log2 = _median_normalised_log2(result_df['coverage'].values)
        log2_ratio = sample_log2 - result_df['log2_reference'].values
        reliable = result_df['reliable'].astype(bool).values
        log2_ratio[~reliable] = np.nan

        # Centre so the bulk of the genome sits at 0 (diploid)
        log2_ratio -= np.nanmedian(log2_ratio)

        result_df['log2_ratio'] = log2_ratio
        result_df['est_copy_number'] = 2 * (2 ** log2_ratio)
        return result_df


class CNVSegmenter:
    """Implements genomic segmentation to identify contiguous CNV regions."""

    def __init__(self, significance_threshold: float = 0.01,
                 min_segments: int = 2,
                 min_diff: float = 0.4):
        """Initialize segmenter.

        Args:
            significance_threshold: Alpha level for change-point detection (reserved)
            min_segments: Minimum number of targets to form a segment
            min_diff: Minimum difference in mean log2R to accept a split
        """
        self.alpha = significance_threshold
        self.min_segments = min_segments
        self.min_diff = min_diff

    def segment(self, log2_df: pd.DataFrame) -> pd.DataFrame:
        """Perform segmentation on Log2 Ratios across chromosomes.

        Targets with NaN log2_ratio (unreliable) are ignored.

        Returns:
            DataFrame of segments with chrom, start, end, log2, num_targets, weight
        """
        all_segments = []
        data = log2_df.dropna(subset=['log2_ratio'])

        for chrom in data['chrom'].unique():
            chrom_data = data[data['chrom'] == chrom].sort_values('start')
            if len(chrom_data) < self.min_segments:
                continue

            values = chrom_data['log2_ratio'].to_numpy()
            change_points = self._find_change_points(values)

            start_idx = 0
            for cp in change_points + [len(values)]:
                segment_values = values[start_idx:cp]
                seg_df = chrom_data.iloc[start_idx:cp]
                seg_mean = float(np.mean(segment_values))
                all_segments.append({
                    'chrom': chrom,
                    'start': int(seg_df['start'].min()),
                    'end': int(seg_df['end'].max()),
                    'log2': seg_mean,
                    'num_targets': len(segment_values),
                    'weight': float(np.sum(1.0 / (0.1 + np.abs(segment_values - seg_mean))))
                })
                start_idx = cp

        return pd.DataFrame(all_segments,
                            columns=['chrom', 'start', 'end', 'log2', 'num_targets', 'weight'])

    def _find_change_points(self, values: np.ndarray) -> List[int]:
        """Simplified Recursive Binary Segmentation (foundation of CBS)."""
        change_points = []
        csum = np.concatenate([[0.0], np.cumsum(values)])
        m = self.min_segments

        def segment_recursive(start, end):
            if end - start < m * 2:
                return
            # Split index i gives left = [start, i), right = [i, end); both >= m long
            idx = np.arange(start + m, end - m + 1)
            left_mean = (csum[idx] - csum[start]) / (idx - start)
            right_mean = (csum[end] - csum[idx]) / (end - idx)
            diff = np.abs(left_mean - right_mean)
            best = int(np.argmax(diff))
            if diff[best] > self.min_diff:
                best_idx = int(idx[best])
                change_points.append(best_idx)
                segment_recursive(start, best_idx)
                segment_recursive(best_idx, end)

        segment_recursive(0, len(values))
        return sorted(change_points)
