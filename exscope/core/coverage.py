"""Coverage calculation using mosdepth.

This module provides a wrapper around mosdepth for efficient coverage calculation
with support for different NGS data types (WGS, WES, targeted panels) and output formats.
"""

import gzip
import shutil
import subprocess
import tempfile
from pathlib import Path
import logging
import pandas as pd
from typing import Optional, Union, Dict, List
import numpy as np
from enum import Enum

from exscope.core.contigs import contig_map

class SequencingType(Enum):
    """Types of NGS sequencing."""
    WGS = "whole_genome"
    WES = "whole_exome"
    PANEL = "targeted_panel"

DEPTH_ENGINES = ('auto', 'mosdepth', 'bedcov')
# mosdepth holds a per-base array for the longest contig (~1-2 GB for human);
# below this much free RAM, `auto` switches to the streaming samtools bedcov.
LOW_MEMORY_THRESHOLD_GB = 4.0


def available_memory_gb() -> Optional[float]:
    """Best-effort estimate of currently available RAM in GB (None if unknown)."""
    try:
        import psutil  # optional
        return psutil.virtual_memory().available / 1e9
    except Exception:
        pass
    try:
        with open('/proc/meminfo') as fh:
            for line in fh:
                if line.startswith('MemAvailable:'):
                    return int(line.split()[1]) * 1024 / 1e9
    except OSError:
        pass
    try:
        import os
        return os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_AVPHYS_PAGES') / 1e9
    except (ValueError, OSError, AttributeError):
        return None


def choose_depth_engine(requested: str = 'auto') -> str:
    """Resolve 'auto' to a concrete engine based on free memory and installed tools."""
    if requested not in DEPTH_ENGINES:
        raise ValueError(f"Unknown depth engine '{requested}'. Choose from {DEPTH_ENGINES}")
    if requested != 'auto':
        return requested
    have_mosdepth = shutil.which('mosdepth') is not None
    have_samtools = shutil.which('samtools') is not None
    if not have_mosdepth and have_samtools:
        return 'bedcov'
    if have_mosdepth and not have_samtools:
        return 'mosdepth'
    mem = available_memory_gb()
    if mem is not None and mem < LOW_MEMORY_THRESHOLD_GB:
        logging.info(f"{mem:.1f} GB RAM available: using low-memory depth engine (samtools bedcov)")
        return 'bedcov'
    return 'mosdepth'


def _name_matches_gene(name, gene_name: str) -> bool:
    """True if a region name (possibly 'A;B|C,D' style) refers to gene_name."""
    if pd.isna(name):
        return False
    name_str = str(name).strip()
    if not name_str or name_str == '.':
        return False
    names = [n.strip() for n in name_str.replace(',', ';').replace('|', ';').split(';')]
    # Exact match, or numbered targets such as BRCA1_1
    return any(n == gene_name or n.startswith(f"{gene_name}_") for n in names)


def select_gene_rows(df: pd.DataFrame, gene_name: str) -> pd.DataFrame:
    """Rows of a coverage table whose name column refers to gene_name."""
    if 'name' not in df.columns:
        return df.iloc[0:0].copy()
    # Cheap substring pre-filter before the exact token match
    candidates = df[df['name'].astype(str).str.contains(gene_name, regex=False)]
    mask = candidates['name'].apply(_name_matches_gene, gene_name=gene_name)
    return candidates[mask].copy()


# chr1 length identifies the common human assemblies
CHR1_LENGTH_TO_BUILD = {
    248956422: 'GRCh38/hg38',
    249250621: 'GRCh37/hg19',
    248387328: 'T2T-CHM13',
}
# Below this fraction of aligned bases on targets, the BED probably does not
# match the BAM (wrong genome build or wrong target file).
MIN_ON_TARGET_FRACTION = 0.10


def detect_build(contig_lengths: Dict[str, int]) -> Optional[str]:
    """Guess the reference build from contig lengths (None if unrecognised)."""
    for name in ('chr1', '1'):
        if name in contig_lengths:
            return CHR1_LENGTH_TO_BUILD.get(contig_lengths[name])
    return None


class CoverageCalculator:
    """Wrapper for mosdepth coverage calculation with NGS-specific optimizations."""
    
    def __init__(self, bam_path: Union[str, Path], seq_type: SequencingType,
                 target_regions: Optional[Union[str, Path]] = None,
                 reference: Optional[Union[str, Path]] = None,
                 threads: int = 4,
                 depth_engine: str = 'auto'):
        """Initialize CoverageCalculator.
        
        Args:
            bam_path: Path to the BAM/CRAM file
            seq_type: Type of sequencing data (WGS, WES, or targeted panel)
            target_regions: BED file with target regions (required for WES/panel)
            reference: Optional path to reference genome (required for CRAM)
            threads: Number of threads to use
            depth_engine: 'mosdepth' (fast, ~1-2 GB RAM), 'bedcov' (streaming,
                a few MB RAM; targets only) or 'auto' (pick by free memory)
        """
        self.bam_path = Path(bam_path)
        self.seq_type = seq_type
        self.depth_engine = choose_depth_engine(depth_engine)
        if self.depth_engine == 'bedcov' and seq_type == SequencingType.WGS:
            if depth_engine == 'bedcov':
                raise ValueError("The bedcov engine needs target regions; use mosdepth for WGS")
            self.depth_engine = 'mosdepth'

        self.target_regions = Path(target_regions) if target_regions else None
        self.reference = Path(reference) if reference else None
        self.threads = threads
        self._contig_renames: Dict[str, str] = {}   # BED name -> BAM name, where they differ
        self._validate_files()
        
    def _validate_files(self):
        """Validate input files and sequencing type requirements."""
        if not self.bam_path.exists():
            raise FileNotFoundError(f"BAM/CRAM file not found: {self.bam_path}")
            
        if self.bam_path.suffix.lower() == '.cram' and not self.reference:
            raise ValueError("Reference genome is required for CRAM files")
            
        if self.reference and not self.reference.exists():
            raise FileNotFoundError(f"Reference file not found: {self.reference}")
            
        # Validate target regions requirement
        if self.seq_type in [SequencingType.WES, SequencingType.PANEL]:
            if not self.target_regions:
                raise ValueError(f"Target regions BED file required for {self.seq_type.value}")
            if not self.target_regions.exists():
                raise FileNotFoundError(f"Target regions file not found: {self.target_regions}")
            
            self._contig_renames = self._match_contigs()

    def _match_contigs(self) -> Dict[str, str]:
        """{BED contig: BAM contig} for names that differ only in style ('chrX' vs 'X')."""
        try:
            import pysam
            with pysam.AlignmentFile(str(self.bam_path), check_sq=False,
                                     reference_filename=str(self.reference) if self.reference else None) as bam:
                bam_names = set(bam.references)
        except Exception as e:
            logging.debug(f"Contig matching skipped: {e}")
            return {}
        opener = gzip.open if str(self.target_regions).endswith('.gz') else open
        with opener(self.target_regions, 'rt') as fh:
            bed_names = {line.split('\t', 1)[0].strip() for line in fh
                         if line.strip() and not line.startswith(('#', 'track', 'browser'))}
        if not bam_names or not bed_names:
            return {}
        matched = contig_map(bed_names, bam_names)
        if not matched:
            logging.warning(f"No chromosome name in {self.target_regions.name} "
                            f"(e.g. '{min(bed_names)}') matches the BAM (e.g. '{min(bam_names)}').")
        renames = {bed: bam for bed, bam in matched.items() if bed != bam}
        if renames:
            bed, bam = min(renames.items())
            logging.info(f"BED and BAM name chromosomes differently ('{bed}' vs '{bam}'); "
                         "matched automatically.")
        return renames

    def _bed_with_bam_names(self, folder: str) -> Path:
        """Copy of the target BED that uses the BAM's chromosome names."""
        out_path = Path(folder) / 'targets.bed'
        opener = gzip.open if str(self.target_regions).endswith('.gz') else open
        with opener(self.target_regions, 'rt') as fh, open(out_path, 'w') as out:
            for line in fh:
                chrom, tab, rest = line.partition('\t')
                out.write(self._contig_renames.get(chrom, chrom) + tab + rest)
        return out_path

    def _restore_bed_names(self, output_prefix: str):
        """Rewrite the regions file (and its index) with the BED's own chromosome names."""
        import pysam
        back = {bam: bed for bed, bam in self._contig_renames.items()}
        gz_path = Path(f"{output_prefix}.regions.bed.gz")
        text_path = gz_path.with_suffix('')
        with gzip.open(gz_path, 'rt') as fh, open(text_path, 'w') as out:
            for line in fh:
                chrom, tab, rest = line.partition('\t')
                out.write(back.get(chrom, chrom) + tab + rest)
        Path(f"{gz_path}.csi").unlink(missing_ok=True)   # index of the old file
        self._compress_and_index(pysam, text_path)

    @staticmethod
    def _compress_and_index(pysam, text_path: Path):
        """bgzip (+ tabix index when the BED is sorted), like mosdepth's output."""
        try:
            pysam.tabix_index(str(text_path), preset='bed', force=True)
        except Exception:
            pysam.tabix_compress(str(text_path), f"{text_path}.gz", force=True)
            text_path.unlink(missing_ok=True)

    def calculate_coverage(self, output_prefix: str, window_size: Optional[int] = None,
                         min_coverage: int = 20) -> Dict:
        """Calculate coverage using mosdepth with sequencing type-specific settings.
        
        Args:
            output_prefix: Prefix for output files
            window_size: Window size for coverage calculation (default: auto-selected)
            min_coverage: Minimum coverage threshold for statistics
            
        Returns:
            Dictionary with coverage statistics
        """
        if self._contig_renames:
            with tempfile.TemporaryDirectory(prefix='exscope_') as tmp:
                self._run_engine(output_prefix, window_size, self._bed_with_bam_names(tmp))
            self._restore_bed_names(output_prefix)
        else:
            self._run_engine(output_prefix, window_size, self.target_regions)
        return self._analyze_coverage(output_prefix, min_coverage)

    def _run_engine(self, output_prefix: str, window_size: Optional[int], bed: Optional[Path]):
        """Run the chosen depth engine on ``bed`` (its names must be the BAM's)."""
        if self.depth_engine == 'bedcov':
            self._run_bedcov(output_prefix, bed)
            return

        cmd = ['mosdepth', '-n', '-t', str(self.threads)]
        
        # Add sequencing type specific parameters
        if self.seq_type == SequencingType.WGS:
            # For WGS, use larger windows for efficiency
            window_size = window_size or 500
            cmd.extend(['-w', str(window_size)])
        else:
            # For WES/Panel, use target regions and per-base coverage
            cmd.extend(['-b', str(bed)])
            
        if self.reference:
            cmd.extend(['-f', str(self.reference)])
            
        cmd.extend([output_prefix, str(self.bam_path)])
        
        try:
            subprocess.run(cmd, check=True, capture_output=True)
        except subprocess.CalledProcessError as e:
            raise RuntimeError(f"Failed to calculate coverage: {e.stderr.decode()}")
            
    def _run_bedcov(self, output_prefix: str, bed: Path):
        """Per-target mean depth with `samtools bedcov`, streamed to disk.

        Writes `{prefix}.regions.bed.gz` in the same layout as mosdepth
        (chrom, start, end[, name], mean depth) so downstream code is unchanged.
        Uses the same read filter as mosdepth's default (UNMAP, SECONDARY,
        QCFAIL, DUP; MAPQ >= 0). Unlike mosdepth it does not correct for
        overlapping mates, so build PoN references and test samples with the
        same engine.
        """
        import pysam

        cmd = ['samtools', 'bedcov']
        if self.reference:
            cmd.extend(['--reference', str(self.reference)])
        cmd.extend([str(bed), str(self.bam_path)])

        text_path = Path(f"{output_prefix}.regions.bed")
        n = 0
        with open(text_path, 'w') as out:
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            for line in proc.stdout:
                f = line.rstrip('\n').split('\t')
                if len(f) < 4:
                    continue
                start, end = int(f[1]), int(f[2])
                mean = float(f[-1]) / (end - start) if end > start else 0.0
                name = f"\t{f[3]}" if len(f) >= 5 else ''
                out.write(f"{f[0]}\t{start}\t{end}{name}\t{mean:.2f}\n")
                n += 1
            stderr = proc.stderr.read()
            if proc.wait() != 0:
                text_path.unlink(missing_ok=True)
                raise RuntimeError(f"samtools bedcov failed: {stderr.strip()}")

        self._compress_and_index(pysam, text_path)
        logging.debug(f"bedcov: wrote {n} regions to {text_path}.gz")

    def _analyze_coverage(self, output_prefix: str, min_coverage: int) -> Dict:
        """Analyze coverage results and generate statistics.
        
        Args:
            output_prefix: Prefix used for mosdepth output files
            min_coverage: Minimum coverage threshold
        """
        # Load coverage data
        coverage_data = self.load_coverage(output_prefix)
        
        # Calculate statistics
        stats = {
            'mean_coverage': coverage_data['coverage'].mean(),
            'median_coverage': coverage_data['coverage'].median(),
            'coverage_uniformity': self._calculate_uniformity(coverage_data['coverage']),
            'pct_above_min': (coverage_data['coverage'] >= min_coverage).mean() * 100
        }
        
        # Add sequencing type specific metrics
        if self.seq_type != SequencingType.WGS:
            stats.update(self._calculate_target_metrics(coverage_data))
            self._check_on_target(coverage_data)
            
        return stats
        
    def _calculate_uniformity(self, coverage: pd.Series) -> float:
        """Calculate coverage uniformity (% within ±20% of mean)."""
        mean_cov = coverage.mean()
        lower = mean_cov * 0.8
        upper = mean_cov * 1.2
        return ((coverage >= lower) & (coverage <= upper)).mean() * 100
        
    def _check_on_target(self, coverage_data: pd.DataFrame):
        """Warn when almost no reads fall on the targets.

        A BAM and BED from different genome builds (e.g. hg19 BAM, hg38 BED)
        share contig names, so the naming check passes, but every target
        then reads ~0x. Compare the depth found on targets with the total
        aligned bases in the BAM.
        """
        try:
            import pysam
            with pysam.AlignmentFile(str(self.bam_path),
                                     reference_filename=str(self.reference) if self.reference else None) as bam:
                lengths = dict(zip(bam.references, bam.lengths))
                build = detect_build(lengths)
                if build:
                    logging.info(f"BAM reference build: {build}")
                mapped = sum(s.mapped for s in bam.get_index_statistics())
                if mapped == 0:
                    return
                # Mean aligned span from a small sample of reads
                spans = []
                for read in bam.fetch(until_eof=True):
                    if not read.is_unmapped and read.reference_end:
                        spans.append(read.reference_end - read.reference_start)
                        if len(spans) >= 2000:
                            break
            if not spans:
                return
            total_aligned = mapped * float(np.mean(spans))
            lengths_t = (coverage_data['end'] - coverage_data['start']).to_numpy()
            on_target = float((coverage_data['coverage'].to_numpy() * lengths_t).sum())
            frac = on_target / total_aligned if total_aligned > 0 else 0.0

            # Targets running off the end of a BAM contig are a sure sign
            over = coverage_data.groupby('chrom', observed=True)['end'].max()
            in_bam = contig_map(over.index, lengths)
            beyond = [c for c, e in over.items() if c in in_bam and e > lengths[in_bam[c]]]

            if beyond:
                logging.warning(f"Targets extend past the end of BAM contigs {beyond[:5]}: "
                                "the BED and BAM are from different genome builds.")
            if frac < MIN_ON_TARGET_FRACTION:
                logging.warning(
                    f"Only {frac:.1%} of aligned bases fall on the targets "
                    f"(BAM build: {build or 'unknown'}). The BED is probably from a different "
                    "genome build or a different capture/panel design; results will be ~0x.")
        except Exception as e:
            logging.debug(f"On-target check skipped: {e}")

    def _calculate_target_metrics(self, coverage_data: pd.DataFrame) -> Dict:
        """Calculate target-specific metrics for WES/Panel data."""
        total_bases = (coverage_data['end'] - coverage_data['start']).sum()
        covered_bases = ((coverage_data['end'] - coverage_data['start'])[coverage_data['coverage'] > 0]).sum()
        
        return {
            'target_bases': total_bases,
            'covered_bases': covered_bases,
            'target_coverage': (covered_bases / total_bases * 100) if total_bases > 0 else 0
        }
        
    def load_coverage(self, output_prefix: str) -> pd.DataFrame:
        """Load coverage results into pandas DataFrame.
        
        Args:
            output_prefix: Prefix used for mosdepth output files
            
        Returns:
            DataFrame with columns: chrom, start, end, name, coverage
        """
        coverage_file = Path(f"{output_prefix}.regions.bed.gz")
            
        if not coverage_file.exists():
            raise FileNotFoundError(f"Coverage file not found: {coverage_file}")
            
        # First read the file without names to check column count
        try:
            # Use pandas but catch the specific EmptyDataError
            df = pd.read_csv(
                coverage_file,
                sep='\t',
                compression='gzip',
                comment='#',
                header=None
            )
        except pd.errors.EmptyDataError:
            logging.error(f"Coverage file {coverage_file} is empty.")
            logging.error("This often happens if there is no overlap between your BAM and BED regions.")
            logging.error("Check if your BAM and BED use the same chromosome naming convention (e.g., 'chr1' vs '1').")
            raise RuntimeError(f"Coverage file is empty. Please check for chromosome naming mismatches between your BAM and BED file.")
        except Exception as e:
            raise RuntimeError(f"Failed to read coverage file {coverage_file}: {e}")
            
        if df.empty:
            raise ValueError(f"Coverage file is empty: {coverage_file}")
            
        # Assign names based on column count
        # For -b option with names: chrom, start, end, name, coverage (5 cols)
        # For -b option without names: chrom, start, end, coverage (4 cols)
        # For window-based coverage: chrom, start, end, coverage (4 cols)
        
        if len(df.columns) == 5:
            df.columns = ['chrom', 'start', 'end', 'name', 'coverage']
        elif len(df.columns) == 4:
            df.columns = ['chrom', 'start', 'end', 'coverage']
            # Add an empty name column to maintain compatibility
            df['name'] = '.'
        else:
            # Fallback for unexpected column counts
            logging.warning(f"Unexpected column count ({len(df.columns)}) in {coverage_file}")
            # Assume last column is coverage, first 3 are coords
            new_cols = ['chrom', 'start', 'end']
            for i in range(3, len(df.columns) - 1):
                new_cols.append(f'col_{i}')
            new_cols.append('coverage')
            df.columns = new_cols
            # Map 'col_3' to 'name' if it exists
            if 'col_3' in df.columns:
                df = df.rename(columns={'col_3': 'name'})
            else:
                df['name'] = '.'
        
        df.attrs['depth_engine'] = self.depth_engine

        # Ensure proper data types
        df['start'] = df['start'].astype(int)
        df['end'] = df['end'].astype(int)
        df['coverage'] = df['coverage'].astype(float)
        
        return df
    
    def get_gene_coverage(self, output_prefix: str, gene_name: str) -> pd.DataFrame:
        """Get coverage data for a specific gene.

        Args:
            output_prefix: Prefix used for mosdepth output files
            gene_name: Name of the gene to extract coverage for

        Returns:
            DataFrame with coverage data for the specified gene
        """
        df = self.load_coverage(output_prefix)
        gene_df = select_gene_rows(df, gene_name)

        if gene_df.empty:
            # Diagnostic logging: show a few unique names from the file to help debug
            unique_names = df['name'].dropna().unique()[:10]
            logging.error(f"Gene '{gene_name}' not found. Available names (first 10): {list(unique_names)}")
            raise ValueError(f"No coverage data found for gene: {gene_name}")

        return gene_df