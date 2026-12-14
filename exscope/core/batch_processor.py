"""Batch processing for multiple genes or regions.

This module provides functionality to process and visualize multiple genes
or genomic regions in parallel, utilizing multiprocessing for efficiency.
"""

import logging
from pathlib import Path

import pandas as pd
from typing import List, Dict, Optional, Union
from dataclasses import dataclass
from concurrent.futures import ProcessPoolExecutor, as_completed

from exscope.core.coverage import (CoverageCalculator, SequencingType,
                                   available_memory_gb, select_gene_rows)
from exscope.core.annotations import AnnotationProcessor
from exscope.visualizers.genomics_track import GenomeVisualizer, GenomicRegion


# Rough peak RSS of one plotting process
PLOT_PROCESS_GB = 0.6        # pyGenomeTracks 'tracks' view
EXON_PROCESS_GB = 0.25       # matplotlib/plotly exon view


def _render_exon_gene(bam_path: str, intervals: list, gene_name: str,
                      reference: Optional[str], min_depth: int, min_exon_length: int,
                      label: str, output_file: str, dpi: int):
    """Worker: read one gene's exon depth and render it.

    Returns (summary dict, per-exon DataFrame) or raises.
    """
    from exscope.core.exon_coverage import load_gene_coverage
    from exscope.visualizers import exon_view
    gene = load_gene_coverage(bam_path, intervals, gene_name, reference=reference,
                              min_depth=min_depth, min_exon_length=min_exon_length, label=label)
    exon_view.render(gene, output_file, dpi=dpi)
    return gene.summary(), gene.to_frame()


def _render_transcript_gene(bam_path: str, transcript, gene_name: str, reference: Optional[str],
                            min_depth: int, region: str, padding: int, targets, reason: str,
                            output_file: str, dpi: int):
    """Worker: one gene numbered by its reporting transcript. Returns (summary, table)."""
    from exscope.core.exon_coverage import load_transcript_coverage
    from exscope.visualizers import exon_view
    gene = load_transcript_coverage(bam_path, transcript, gene_name, reference=reference,
                                    min_depth=min_depth, region=region, padding=padding,
                                    targets=targets, reason=reason)
    exon_view.render(gene, output_file, dpi=dpi)
    return gene.summary(), gene.to_frame()


def _plot_gene(gene_name: str, region: GenomicRegion, coverage_file: str,
               annotation_path: str, output_file: str, dpi: int,
               mean_coverage: float) -> Optional[str]:
    """Render one gene's tracks. Returns an error message, or None on success."""
    try:
        visualizer = GenomeVisualizer(dpi=dpi)
        if Path(coverage_file).exists():
            visualizer.add_coverage_track(
                coverage_file, title=f"{gene_name} Coverage ({mean_coverage:.1f}x)")
        visualizer.add_coverage_track(annotation_path, title="Target Regions", color="#1F78B4")
        visualizer.plot(region=region, output=output_file, width=40, height_per_track=2)
        return None
    except Exception as e:
        return str(e)


@dataclass
class GeneTarget:
    """Represents a gene target for visualization."""
    name: str
    region: Optional[GenomicRegion] = None
    
    def __str__(self) -> str:
        if self.region:
            return f"{self.name} ({self.region})"
        return self.name


class BatchProcessor:
    """Process and visualize multiple genes in batch mode."""
    
    def __init__(self, bam_path: Union[str, Path],
                 annotation_path: Union[str, Path],
                 output_dir: Union[str, Path],
                 reference: Optional[Union[str, Path]] = None,
                 threads: int = 4,
                 dpi: int = 100,
                 depth_engine: str = 'auto',
                 plot_workers: Optional[int] = None,
                 view: str = 'exon',
                 output_format: str = 'png',
                 min_depth: int = 20,
                 min_exon_length: int = 20,
                 transcripts: Optional[Union[str, Path]] = None,
                 transcript_ids: Optional[List[str]] = None,
                 region: str = 'cds',
                 padding: int = 0):
        """Initialize batch processor.
        
        Args:
            bam_path: Path to BAM/CRAM file
            annotation_path: Path to annotation file (BED/GTF/GFF)
            output_dir: Directory for output files
            reference: Reference genome (required for CRAM)
            threads: Threads for depth calculation and max plotting processes
            dpi: Image resolution
            depth_engine: 'auto', 'mosdepth' or 'bedcov' (see CoverageCalculator)
            plot_workers: Fixed number of plotting processes (default: fit to free RAM)
            view: 'exon' (collapsed-intron exon view) or 'tracks' (pyGenomeTracks)
            output_format: Exon view format: png, pdf, svg or html
            min_depth: Depth threshold for flagging bases/exons (exon view)
            min_exon_length: Minimum merged exon length kept (exon view)
            transcripts: GTF for transcript exon numbering (a GTF annotation is used
                automatically); the transcript per gene is MANE Select when tagged
            transcript_ids: Transcript IDs to use instead of the automatic choice
            region: 'cds' or 'exon' regions of the transcript (transcript mode)
            padding: Intronic flank added to each region (transcript mode)
        """
        if view not in ('exon', 'tracks'):
            raise ValueError(f"Unknown view '{view}'")
        self.bam_path = Path(bam_path)
        self.annotation_path = Path(annotation_path)
        self.output_dir = Path(output_dir)
        self.reference = Path(reference) if reference else None
        self.threads = threads
        self.dpi = dpi
        self.depth_engine = depth_engine
        self.plot_workers = plot_workers
        self.view = view
        self.output_format = output_format.lstrip('.').lower()
        self.min_depth = min_depth
        self.min_exon_length = min_exon_length
        self.transcripts = transcripts
        self.transcript_ids = list(transcript_ids or [])
        self.region = region
        self.padding = padding
        self._coverage_df = None
        
        # Create output directory
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        self._annotation_processor = None
        
        logging.info(f"Batch processor initialized with {threads} threads")
    
    @property
    def annotation_processor(self) -> AnnotationProcessor:
        """Created on first use: transcript-numbered exon views never need it (and a
        whole-genome GTF would otherwise be loaded into a gffutils database)."""
        if self._annotation_processor is None:
            self._annotation_processor = AnnotationProcessor(self.annotation_path)
        return self._annotation_processor

    def extract_gene_regions(self, gene_names: List[str]) -> Dict[str, GenomicRegion]:
        """Extract genomic regions for multiple genes.
        
        Args:
            gene_names: List of gene names to extract
            
        Returns:
            Dictionary mapping gene names to their genomic regions
        """
        regions = {}
        
        for gene_name in gene_names:
            try:
                filtered = self.annotation_processor.get_gene_regions(gene_name)
                
                if filtered:
                    regions[gene_name] = GenomicRegion(
                        chrom=filtered[0].chrom,
                        start=min(int(f.start) for f in filtered),
                        end=max(int(f.end) for f in filtered)
                    )
                else:
                    logging.warning(f"Gene {gene_name} not found in annotation")
                    
            except Exception as e:
                logging.error(f"Failed to extract region for {gene_name}: {e}")
                
        return regions
    
    def compute_coverage(self) -> str:
        """Run the depth engine once over all targets; return the output prefix."""
        prefix = str(self.output_dir / f"{self.bam_path.stem}_coverage")
        calculator = CoverageCalculator(
            bam_path=self.bam_path,
            seq_type=SequencingType.PANEL,
            target_regions=self.annotation_path,
            reference=self.reference,
            threads=self.threads,
            depth_engine=self.depth_engine,
        )
        logging.info(f"Calculating depth once for all targets (engine: {calculator.depth_engine})")
        calculator.calculate_coverage(prefix)
        self._coverage_df = calculator.load_coverage(prefix)
        return prefix

    def _plot_workers(self, n_genes: int) -> int:
        """Number of concurrent plotting processes that fit in free memory."""
        if self.plot_workers:
            return max(1, min(self.plot_workers, n_genes))
        mem = available_memory_gb()
        per_process = EXON_PROCESS_GB if self.view == 'exon' else PLOT_PROCESS_GB
        by_mem = int(mem / per_process) if mem is not None else 1
        return max(1, min(self.threads, n_genes, by_mem))

    def process_genes(self, gene_names: List[str], parallel: bool = True) -> List[Dict]:
        """Process multiple genes and generate visualizations.

        Depth is computed once for the whole target set and sliced per gene;
        only plotting runs in parallel, with the number of processes capped
        by available memory.

        Args:
            gene_names: List of gene names to process
            parallel: Whether to plot genes in parallel

        Returns:
            List of processing results for each gene
        """
        logging.info(f"Processing {len(gene_names)} genes")

        if self.view == 'exon':
            return self._process_genes_exon_view(gene_names, parallel)

        gene_regions = self.extract_gene_regions(gene_names)
        if not gene_regions:
            raise ValueError("No valid gene regions found")

        prefix = self.compute_coverage()
        coverage_file = Path(f"{prefix}.regions.bed.gz")

        # Report genes missing from the annotation, as the exon view does
        results: List[Dict] = [{'gene': g, 'status': 'failed', 'error': 'Gene not found in annotation'}
                               for g in dict.fromkeys(gene_names) if g not in gene_regions]
        jobs = []
        for gene_name, region in gene_regions.items():
            gene_df = select_gene_rows(self._coverage_df, gene_name)
            if gene_df.empty:
                results.append({'gene': gene_name, 'status': 'failed',
                                'error': 'No coverage rows for gene in target file'})
                continue
            stats = {
                'gene': gene_name,
                'status': 'success',
                'mean_coverage': float(gene_df['coverage'].mean()),
                'median_coverage': float(gene_df['coverage'].median()),
                'regions': len(gene_df),
                'output': str(self.output_dir / f"{gene_name}_visualization.png"),
            }
            jobs.append((stats, (gene_name, region, str(coverage_file),
                                 str(self.annotation_path), stats['output'],
                                 self.dpi, stats['mean_coverage'])))
        # Free the table before forking plot workers
        self._coverage_df = None

        workers = self._plot_workers(len(jobs)) if parallel else 1
        logging.info(f"Plotting {len(jobs)} genes with {workers} process(es)")

        def _record(stats, error):
            if error:
                logging.warning(f"✗ Failed {stats['gene']}: {error}")
                stats = {'gene': stats['gene'], 'status': 'failed', 'error': error}
            else:
                logging.info(f"✓ Completed {stats['gene']}")
            results.append(stats)

        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as executor:
                futures = {executor.submit(_plot_gene, *args): stats for stats, args in jobs}
                for future in as_completed(futures):
                    try:
                        _record(futures[future], future.result())
                    except Exception as e:  # worker crashed (e.g. killed for memory)
                        _record(futures[future], str(e))
        else:
            for stats, args in jobs:
                _record(stats, _plot_gene(*args))

        successful = sum(1 for r in results if r['status'] == 'success')
        logging.info(f"Batch processing complete: {successful} successful, "
                     f"{len(results) - successful} failed")
        return results

    def _process_genes_exon_view(self, gene_names: List[str], parallel: bool) -> List[Dict]:
        """Exon view: each worker reads only its gene's exons from the BAM.

        No whole-target depth pass is needed, so memory and time scale with the
        genes requested. Writes one image per gene plus `exon_coverage.tsv`.
        """
        from exscope.core.annotations import AnnotationFormat
        from exscope.core.transcripts import transcript_source

        results: List[Dict] = []
        jobs = []   # (gene, worker function, args, output path)
        tx_path = transcript_source(self.annotation_path, self.transcripts)
        if tx_path is not None:
            label = 'Exon'
            jobs = self._transcript_jobs(gene_names, tx_path, results)
            gene_names_todo = []
        else:
            regions = self.annotation_processor.get_regions_for_genes(gene_names)
            label = 'Target' if self.annotation_processor.format == AnnotationFormat.BED else 'Exon'
            gene_names_todo = list(dict.fromkeys(gene_names))
        for gene_name in gene_names_todo:
            ivs = regions.get(gene_name) or []
            if not ivs:
                logging.warning(f"Gene {gene_name} not found in annotation")
                results.append({'gene': gene_name, 'status': 'failed',
                                'error': 'Gene not found in annotation'})
                continue
            # Plain tuples: cheap to send to worker processes
            tuples = [(iv.chrom, int(iv.start), int(iv.end),
                       iv.strand if len(iv.fields) >= 6 else '.') for iv in ivs]
            output = self.output_dir / f"{gene_name}_exons.{self.output_format}"
            jobs.append((gene_name, _render_exon_gene,
                         (str(self.bam_path), tuples, gene_name,
                          str(self.reference) if self.reference else None,
                          self.min_depth, self.min_exon_length, label, str(output), self.dpi),
                         str(output)))

        workers = self._plot_workers(len(jobs)) if parallel and jobs else 1
        logging.info(f"Rendering {len(jobs)} genes with {workers} process(es)")
        tables = []

        def _record(gene_name, output, outcome=None, error=None):
            if error:
                logging.warning(f"✗ Failed {gene_name}: {error}")
                results.append({'gene': gene_name, 'status': 'failed', 'error': error})
                return
            summary, table = outcome
            tables.append(table)
            logging.info(f"✓ Completed {gene_name}")
            results.append({
                'gene': gene_name, 'status': 'success', 'output': output,
                'mean_coverage': summary['mean_depth'],
                'median_coverage': summary['median_depth'],
                'pct_at_min_depth': summary['pct_at_min_depth'],
                'regions': summary['n_exons'],
                'exons_below': summary['exons_fail'] + summary['exons_partial'],
                'transcript': summary.get('transcript', ''),
            })

        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as executor:
                futures = {executor.submit(fn, *args): (g, out) for g, fn, args, out in jobs}
                for future in as_completed(futures):
                    g, out = futures[future]
                    try:
                        _record(g, out, outcome=future.result())
                    except Exception as e:
                        _record(g, out, error=str(e))
        else:
            for g, fn, args, out in jobs:
                try:
                    _record(g, out, outcome=fn(*args))
                except Exception as e:
                    _record(g, out, error=str(e))

        if tables:
            combined = pd.concat(tables, ignore_index=True)
            order = {g: i for i, g in enumerate(gene_names)}
            combined = combined.sort_values('gene', key=lambda c: c.map(order), kind='stable')
            path = self.output_dir / 'exon_coverage.tsv'
            combined.to_csv(path, sep='\t', index=False)
            logging.info(f"Per-{label.lower()} coverage table: {path}")

        successful = sum(1 for r in results if r['status'] == 'success')
        logging.info(f"Batch processing complete: {successful} successful, "
                     f"{len(results) - successful} failed")
        return results

    def _transcript_jobs(self, gene_names: List[str], tx_path: Path, results: List[Dict]) -> list:
        """Pick each gene's reporting transcript (one GTF pass) and build worker jobs."""
        from exscope.core.transcripts import is_bed, read_targets, read_transcripts, select_transcript

        genes = list(dict.fromkeys(gene_names))
        logging.info(f"Reading transcripts from {tx_path.name}")
        found = read_transcripts(tx_path, genes)
        chosen = {}
        for g in genes:
            if not found.get(g):
                logging.warning(f"Gene {g} not found in {tx_path.name}")
                results.append({'gene': g, 'status': 'failed',
                                'error': f'Gene not found in {tx_path.name}'})
                continue
            try:
                tx, why = select_transcript(found[g], self.transcript_ids or None)
            except ValueError as e:
                results.append({'gene': g, 'status': 'failed', 'error': str(e)})
                continue
            if why != 'MANE Select' and why != 'requested':
                logging.warning(f"{g}: no MANE Select transcript; using {tx.id} ({why})")
            logging.info(f"{g}: {tx.id} ({why})")
            chosen[g] = (tx, why)

        targets = {}
        if is_bed(self.annotation_path) and chosen:
            targets = read_targets(self.annotation_path,
                                   {g: (tx.chrom, tx.start - self.padding, tx.end + self.padding)
                                    for g, (tx, _) in chosen.items()})
        jobs = []
        for g, (tx, why) in chosen.items():
            output = self.output_dir / f"{g}_exons.{self.output_format}"
            jobs.append((g, _render_transcript_gene,
                         (str(self.bam_path), tx, g, str(self.reference) if self.reference else None,
                          self.min_depth, self.region, self.padding,
                          targets.get(g) if targets else None, why, str(output), self.dpi),
                         str(output)))
        return jobs

    def generate_summary_report(self, results: List[Dict], output_file: Optional[Path] = None):
        """Generate a summary report of batch processing results.
        
        Args:
            results: List of processing results
            output_file: Optional path for summary report
        """
        if not output_file:
            output_file = self.output_dir / "batch_summary.txt"
        
        with open(output_file, 'w') as f:
            f.write("=" * 60 + "\n")
            f.write("Batch Processing Summary\n")
            f.write("=" * 60 + "\n\n")
            
            successful = [r for r in results if r['status'] == 'success']
            failed = [r for r in results if r['status'] == 'failed']
            
            f.write(f"Total genes: {len(results)}\n")
            f.write(f"Successful: {len(successful)}\n")
            f.write(f"Failed: {len(failed)}\n\n")
            
            if successful:
                f.write("Successful Genes:\n")
                f.write("-" * 60 + "\n")
                for r in successful:
                    line = (f"  {r['gene']}: {r['mean_coverage']:.1f}x mean coverage, "
                            f"{r['regions']} regions")
                    if 'pct_at_min_depth' in r:
                        line += (f", {r['pct_at_min_depth']:.1f}% bases >= {self.min_depth}x, "
                                 f"{r['exons_below']} below threshold")
                    if r.get('transcript'):
                        line += f" [{r['transcript']}]"
                    f.write(line + "\n")
                f.write("\n")
            
            if failed:
                f.write("Failed Genes:\n")
                f.write("-" * 60 + "\n")
                for r in failed:
                    f.write(f"  {r['gene']}: {r.get('error', 'Unknown error')}\n")
        
        logging.info(f"Summary report saved to: {output_file}")
