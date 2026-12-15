"""Per-exon, per-base coverage for one gene.

Reads depth straight from the BAM/CRAM for the gene's exons only, so memory
and time scale with the gene, not the exome. This is the data model behind
the exon view (exscope.visualizers.exon_view).
"""

import logging
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from exscope.core.contigs import contig_key, resolve_contig
from exscope.core.transcripts import (REGION_CDS, Transcript, overlap_fraction)

DEFAULT_MIN_DEPTH = 20
DEFAULT_MIN_EXON_LENGTH = 20

# Exon status by the fraction of bases at or above the depth threshold
STATUS_PASS = 'pass'        # every base >= threshold
STATUS_PARTIAL = 'partial'  # some bases below threshold
STATUS_FAIL = 'fail'        # most bases below threshold (or no reads)
FAIL_FRACTION = 0.5


@dataclass
class Exon:
    """One exon (or capture target), 0-based half-open coordinates."""
    number: int
    chrom: str
    start: int
    end: int
    depth: Optional[np.ndarray] = field(default=None, repr=False)
    log2_ratio: Optional[float] = None
    log2_spread: Optional[float] = None
    pct_targeted: Optional[float] = None   # % of bases inside capture targets

    @property
    def length(self) -> int:
        return self.end - self.start

    def frac_at_least(self, threshold: float) -> float:
        return float(np.mean(self.depth >= threshold)) if self.depth is not None and self.depth.size else 0.0

    def status(self, threshold: float) -> str:
        frac = self.frac_at_least(threshold)
        if frac >= 1.0:
            return STATUS_PASS
        if frac < FAIL_FRACTION:
            return STATUS_FAIL
        return STATUS_PARTIAL


@dataclass
class GeneCoverage:
    """Exons of one gene with per-base depth, in transcription order."""
    gene: str
    sample: str
    chrom: str
    strand: str                  # '+', '-' or '.'
    exons: List[Exon]
    min_depth: int = DEFAULT_MIN_DEPTH
    label: str = 'Exon'          # 'Exon' for gene models, 'Target' for capture BEDs
    transcript: Optional[Transcript] = None   # reporting transcript, when numbering follows one
    transcript_reason: str = ''               # why it was chosen (e.g. 'MANE Select')
    region_mode: str = ''                     # 'cds' or 'exon' (transcript mode only)
    padding: int = 0

    @property
    def all_depth(self) -> np.ndarray:
        parts = [e.depth for e in self.exons if e.depth is not None]
        return np.concatenate(parts) if parts else np.zeros(0, dtype=np.float32)

    @property
    def start(self) -> int:
        return min(e.start for e in self.exons)

    @property
    def end(self) -> int:
        return max(e.end for e in self.exons)

    @property
    def has_log2(self) -> bool:
        return any(e.log2_ratio is not None and np.isfinite(e.log2_ratio) for e in self.exons)

    def summary(self) -> dict:
        d = self.all_depth
        statuses = [e.status(self.min_depth) for e in self.exons]
        return {
            'gene': self.gene,
            'sample': self.sample,
            'region': f"{self.chrom}:{self.start + 1:,}-{self.end:,}",
            'strand': self.strand,
            'n_exons': len(self.exons),
            'bases': int(d.size),
            'mean_depth': float(d.mean()) if d.size else 0.0,
            'median_depth': float(np.median(d)) if d.size else 0.0,
            'pct_at_min_depth': float(np.mean(d >= self.min_depth) * 100) if d.size else 0.0,
            'exons_pass': statuses.count(STATUS_PASS),
            'exons_partial': statuses.count(STATUS_PARTIAL),
            'exons_fail': statuses.count(STATUS_FAIL),
            'transcript': self.transcript.id if self.transcript else '',
            'exons_not_targeted': [e.number for e in self.exons
                                   if e.pct_targeted is not None and e.pct_targeted == 0],
        }

    def to_frame(self) -> pd.DataFrame:
        """One row per exon: coordinates and depth statistics."""
        rows = []
        for e in self.exons:
            d = e.depth if e.depth is not None else np.zeros(0)
            low = d < self.min_depth
            row = {
                'gene': self.gene,
                'sample': self.sample,
            }
            if self.transcript is not None:
                row['transcript'] = self.transcript.id
            row.update({
                self.label.lower(): e.number,
                'chrom': e.chrom,
                'start': e.start,
                'end': e.end,
                'length': e.length,
                'mean_depth': round(float(d.mean()), 1) if d.size else 0.0,
                'median_depth': float(np.median(d)) if d.size else 0.0,
                'min_depth': int(d.min()) if d.size else 0,
                f'pct_ge_{self.min_depth}x': round(float((~low).mean() * 100), 2) if d.size else 0.0,
                'bases_below': int(low.sum()),
                'low_intervals': _low_intervals(e, self.min_depth),
                'status': e.status(self.min_depth),
                'log2_ratio': None if e.log2_ratio is None else round(float(e.log2_ratio), 3),
            })
            if self.transcript is not None:
                row['hgvs_region'] = self.transcript.hgvs_range(e.start, e.end)
                row['low_intervals_hgvs'] = _low_intervals_hgvs(e, self.min_depth, self.transcript)
            if e.pct_targeted is not None:
                row['pct_targeted'] = round(e.pct_targeted, 1)
            rows.append(row)
        return pd.DataFrame(rows)


def _low_spans(exon: Exon, threshold: float) -> List[Tuple[int, int]]:
    """0-based half-open genomic spans where depth < threshold."""
    if exon.depth is None or not exon.depth.size:
        return []
    low = np.concatenate([[False], exon.depth < threshold, [False]])
    edges = np.flatnonzero(np.diff(low.astype(np.int8)))
    return [(exon.start + a, exon.start + b) for a, b in zip(edges[::2], edges[1::2])]


def _join(parts: List[str], limit: int) -> str:
    text = ','.join(parts[:limit])
    return text + (f",+{len(parts) - limit} more" if len(parts) > limit else '')


def _low_intervals(exon: Exon, threshold: float, limit: int = 5) -> str:
    """Genomic intervals (1-based, inclusive) where depth < threshold, as text."""
    spans = [(a + 1, b) for a, b in _low_spans(exon, threshold)]
    return _join([f"{a}-{b}" if a != b else f"{a}" for a, b in spans], limit)


def _low_intervals_hgvs(exon: Exon, threshold: float, transcript: Transcript, limit: int = 5) -> str:
    """Low-depth intervals in HGVS c./n. notation, 5'->3'."""
    spans = _low_spans(exon, threshold)
    if transcript.strand == '-':
        spans = spans[::-1]
    return _join([transcript.hgvs_range(a, b) for a, b in spans], limit)


def build_exons(intervals: Iterable, min_length: int = DEFAULT_MIN_EXON_LENGTH,
                merge_gap: int = 0) -> Tuple[str, str, List[Exon]]:
    """Merge annotation intervals into a numbered exon list.

    Accepts pybedtools Intervals or (chrom, start, end[, strand]) tuples.
    Overlapping intervals (e.g. exons of several transcripts, or overlapping
    capture targets) are merged; pieces shorter than ``min_length`` (such as
    single-base variant sites in annotated target BEDs) are dropped. Exons are
    numbered 5'->3' when the strand is known, else in genomic order.

    Returns:
        (chrom, strand, exons)
    """
    rows = []
    strands = Counter()
    for iv in intervals:
        if isinstance(iv, (tuple, list)):
            chrom, start, end = str(iv[0]), int(iv[1]), int(iv[2])
            strand = iv[3] if len(iv) > 3 else '.'
        else:
            chrom, start, end = str(iv.chrom), int(iv.start), int(iv.end)
            try:
                strand = iv.strand or '.'
            except Exception:
                strand = '.'
        if end > start:
            rows.append((chrom, start, end))
            if strand in ('+', '-'):
                strands[strand] += 1
    if not rows:
        raise ValueError("No intervals to build exons from")

    # A gene should sit on one contig; PAR genes on X/Y keep the larger side
    by_chrom = Counter()
    for c, s, e in rows:
        by_chrom[c] += e - s
    chrom = by_chrom.most_common(1)[0][0]
    if len(by_chrom) > 1:
        logging.warning(f"Gene intervals span several contigs {list(by_chrom)}; using {chrom}")
    rows = sorted((s, e) for c, s, e in rows if c == chrom)

    merged: List[List[int]] = []
    for s, e in rows:
        if merged and s <= merged[-1][1] + merge_gap:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    merged = [m for m in merged if m[1] - m[0] >= min_length]
    if not merged:
        raise ValueError(f"All intervals are shorter than {min_length} bp")

    strand = strands.most_common(1)[0][0] if strands else '.'
    if strand == '-':
        merged = merged[::-1]
    exons = [Exon(number=i + 1, chrom=chrom, start=s, end=e) for i, (s, e) in enumerate(merged)]
    return chrom, strand, exons


def read_exon_depth(bam_path: Union[str, Path], exons: Sequence[Exon],
                    reference: Optional[Union[str, Path]] = None) -> None:
    """Fill ``exon.depth`` with per-base depth from the BAM/CRAM.

    Uses the same read filter as mosdepth/samtools defaults (skips unmapped,
    secondary, QC-fail and duplicate reads) and counts every base call
    regardless of base quality. Memory is proportional to the exon lengths.
    """
    import pysam
    with pysam.AlignmentFile(str(bam_path),
                             reference_filename=str(reference) if reference else None) as bam:
        names = {c: resolve_contig(c, bam.references) for c in {e.chrom for e in exons}}
        for exon in exons:
            contig = names[exon.chrom]     # 'chrX' in the annotation may be 'X' in the BAM
            if contig is None:
                raise ValueError(f"Contig {exon.chrom} is not in {bam_path} "
                                 f"(its contigs look like {', '.join(bam.references[:3])})")
            acgt = bam.count_coverage(contig, exon.start, exon.end,
                                      quality_threshold=0, read_callback='all')
            exon.depth = np.sum(np.asarray(acgt, dtype=np.float32), axis=0)


def attach_log2(gene: GeneCoverage, log2_df: pd.DataFrame,
                reference_df: Optional[pd.DataFrame] = None) -> None:
    """Attach length-weighted log2 ratios (and PoN spread) to each exon.

    ``log2_df`` holds per-target ratios from CNVProcessor.calculate_log2_ratios;
    targets are matched to exons by overlap.
    """
    key = contig_key(gene.chrom)
    rows = log2_df[log2_df['chrom'].astype(str).map(contig_key) == key]
    rows = rows[(rows['end'] > gene.start) & (rows['start'] < gene.end)]
    spread = None
    if reference_df is not None and 'spread' in reference_df.columns:
        spread = reference_df[['chrom', 'start', 'end', 'spread']]
        rows = rows.merge(spread, on=['chrom', 'start', 'end'], how='left')
    for exon in gene.exons:
        hit = rows[(rows['end'] > exon.start) & (rows['start'] < exon.end)]
        hit = hit[np.isfinite(hit['log2_ratio'])]
        if hit.empty:
            continue
        overlap = (np.minimum(hit['end'], exon.end) - np.maximum(hit['start'], exon.start)).clip(lower=1)
        exon.log2_ratio = float(np.average(hit['log2_ratio'], weights=overlap))
        if spread is not None and hit['spread'].notna().any():
            ok = hit['spread'].notna()
            exon.log2_spread = float(np.average(hit.loc[ok, 'spread'], weights=overlap[ok]))


def load_gene_coverage(bam_path: Union[str, Path], intervals: Iterable, gene: str,
                       sample: Optional[str] = None,
                       reference: Optional[Union[str, Path]] = None,
                       min_depth: int = DEFAULT_MIN_DEPTH,
                       min_exon_length: int = DEFAULT_MIN_EXON_LENGTH,
                       label: str = 'Exon') -> GeneCoverage:
    """Build exons from annotation intervals and read their depth."""
    chrom, strand, exons = build_exons(intervals, min_length=min_exon_length)
    read_exon_depth(bam_path, exons, reference)
    return GeneCoverage(gene=gene, sample=sample or Path(bam_path).stem.split('.')[0],
                        chrom=chrom, strand=strand, exons=exons,
                        min_depth=min_depth, label=label)


def load_transcript_coverage(bam_path: Union[str, Path], transcript: Transcript, gene: str,
                             sample: Optional[str] = None,
                             reference: Optional[Union[str, Path]] = None,
                             min_depth: int = DEFAULT_MIN_DEPTH,
                             region: str = REGION_CDS, padding: int = 0,
                             targets: Optional[Sequence[Tuple[int, int]]] = None,
                             reason: str = '') -> GeneCoverage:
    """Coverage of a reporting transcript's exons, numbered as in the transcript.

    ``region`` is 'cds' (coding part of each exon; UTR-only exons dropped) or
    'exon'; ``padding`` adds intronic flank (e.g. 20 for splice sites).
    ``targets`` (merged capture intervals on the same contig) fill
    ``pct_targeted`` so design gaps can be told apart from poor sequencing.
    """
    regions = transcript.regions(region, padding)
    if not regions:
        raise ValueError(f"{transcript.id} has no {region} regions")
    exons = [Exon(number=n, chrom=transcript.chrom, start=s, end=e) for n, s, e in regions]
    read_exon_depth(bam_path, exons, reference)
    if targets is not None:
        for e in exons:
            e.pct_targeted = 100.0 * overlap_fraction(e.start, e.end, targets)
    return GeneCoverage(gene=gene, sample=sample or Path(bam_path).stem.split('.')[0],
                        chrom=transcript.chrom, strand=transcript.strand, exons=exons,
                        min_depth=min_depth, label='Exon', transcript=transcript,
                        transcript_reason=reason, region_mode=region, padding=padding)
