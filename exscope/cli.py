#!/usr/bin/env python3
"""ExScope: Enhanced command-line interface with batch processing and advanced features.

This module provides a user-friendly CLI for genomic visualization with support for:
- Single gene visualization
- Batch processing of multiple genes
- Whole chromosome visualization
- Integration with established tools (mosdepth, samtools, pyGenomeTracks)
"""

import argparse
import sys
import tempfile
import logging
from pathlib import Path
from typing import List

import numpy as np

from exscope import __version__

from exscope.core.coverage import CoverageCalculator, SequencingType
from exscope.core.batch_processor import BatchProcessor
from exscope.visualizers.genomics_track import GenomeVisualizer, GenomicRegion
from exscope.core.annotations import AnnotationProcessor, AnnotationFormat
from exscope.core.exon_coverage import (DEFAULT_MIN_DEPTH, DEFAULT_MIN_EXON_LENGTH,
                                        load_transcript_coverage,
                                        attach_log2, load_gene_coverage)
from exscope.visualizers import exon_view
from exscope.core.contigs import resolve_contig
from exscope.core.transcripts import (is_bed, read_targets, read_transcripts,
                                      select_transcript, transcript_source)
from exscope.core.chromosome_coverage import ChromosomeCoverageAnalyzer, ChromosomeAnalysisResult
from exscope.visualizers.chromosome_plot import ChromosomePlotter
from exscope.core.cnv import CNVReferenceBuilder, CNVProcessor, CNVSegmenter


def setup_logging(verbose: bool = False):
    """Configure logging based on verbosity level."""
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format='%(asctime)s - %(levelname)s - %(message)s'
    )


def build_reference(args):
    """Build a Pool of Normals reference."""
    # Parse BAM files
    if args.bams_file:
        with open(args.bams_file) as f:
            bam_files = [line.strip() for line in f if line.strip()]
    else:
        bam_files = args.bams
        
    logging.info(f"Building reference from {len(bam_files)} samples")
    
    try:
        builder = CNVReferenceBuilder(
            target_bed=args.annotation,
            output_path=args.output,
            threads=args.threads,
            depth_engine=getattr(args, 'depth_engine', 'auto')
        )
        
        builder.build_reference(
            bam_files=bam_files,
            reference_fasta=args.reference
        )
        
        print(f"\n✓ Pool of Normals reference saved to: {args.output}")
        print(f"  Targets: {args.annotation}")
        print(f"  Normal samples processed: {len(bam_files)}")
        
    except Exception as e:
        logging.error(f"Failed to build reference: {e}")
        sys.exit(1)


def run_segmentation(args):
    """Run CNV segmentation and generate whole-genome profile."""
    logging.info(f"Running CNV segmentation for: {args.bam}")
    
    try:
        # 1. Calculate coverage
        calculator = CoverageCalculator(
            bam_path=args.bam,
            seq_type=SequencingType.PANEL,
            target_regions=args.annotation,
            reference=args.reference,
            threads=args.threads,
            depth_engine=getattr(args, 'depth_engine', 'auto')
        )
        
        out = Path(args.output)
        output_prefix = str(out.with_name(out.stem + '_coverage'))
        calculator.calculate_coverage(output_prefix)
        coverage_df = calculator.load_coverage(output_prefix)
        
        # 2. Calculate Log2 Ratios
        cnv_proc = CNVProcessor(args.pon_reference)
        log2_df = cnv_proc.calculate_log2_ratios(coverage_df)
        
        # 3. Segment
        segmenter = CNVSegmenter()
        segments_df = segmenter.segment(log2_df)
        
        # 4. Save segments
        segments_path = str(out.with_name(out.stem + '_segments.tsv'))
        segments_df.to_csv(segments_path, sep='\t', index=False)
        
        # 5. Visualize
        plotter = ChromosomePlotter(width=1600, height=800)
        plotter.plot_cnv_profile(
            log2_df=log2_df,
            segments_df=segments_df,
            output=args.output
        )
        
        print(f"\n✓ CNV Segmentation complete!")
        print(f"  Profile plot: {args.output}")
        print(f"  Segments table: {segments_path}")
        print(f"  Significant segments: {len(segments_df[np.abs(segments_df['log2']) > 0.4])}")
        
    except Exception as e:
        import traceback
        logging.error(f"Segmentation failed: {e}")
        traceback.print_exc()
        sys.exit(1)


def _single_exon_view(args):
    """Exon-centric view: depth read only for the gene's exons."""
    tx_path = transcript_source(args.annotation, args.transcripts)

    if tx_path is not None:
        # Numbering and HGVS positions follow one reporting transcript (MANE Select by default)
        found = read_transcripts(tx_path, [args.gene]).get(args.gene)
        if not found:
            raise ValueError(f"Gene {args.gene} not found in {tx_path.name}")
        tx, why = select_transcript(found, args.transcript)
        if why not in ('MANE Select', 'requested'):
            logging.warning(f"No MANE Select transcript for {args.gene}; using {tx.id} ({why}). "
                            "Pass --transcript to choose another.")
        targets = None
        if is_bed(args.annotation):
            targets = read_targets(args.annotation, {'g': (tx.chrom, tx.start - args.padding,
                                                           tx.end + args.padding)})['g']
        gene = load_transcript_coverage(
            args.bam, tx, args.gene, reference=args.reference, min_depth=args.min_depth,
            region=args.region, padding=args.padding, targets=targets, reason=why)
    else:
        if args.transcript:
            raise ValueError("--transcript needs a GTF: pass --transcripts <file.gtf>")
        annotation_proc = AnnotationProcessor(args.annotation)
        intervals = annotation_proc.get_gene_regions(args.gene)
        if not intervals:
            raise ValueError(f"Gene {args.gene} not found in annotation file")
        gene = load_gene_coverage(
            args.bam, intervals, args.gene, reference=args.reference,
            min_depth=args.min_depth, min_exon_length=args.min_exon_length,
            label='Target' if annotation_proc.format == AnnotationFormat.BED else 'Exon')

    if args.pon_reference:
        if not is_bed(args.annotation):
            raise ValueError("--pon-reference needs the target BED used to build the reference, "
                             "not a GTF/GFF")
        # Ratios need whole-sample normalisation, so depth over all targets is required here
        calculator = CoverageCalculator(
            bam_path=args.bam, seq_type=SequencingType.PANEL, target_regions=args.annotation,
            reference=args.reference, threads=args.threads, depth_engine=args.depth_engine)
        with tempfile.TemporaryDirectory(prefix='exscope_') as tmp:
            prefix = str(Path(tmp) / 'targets')
            calculator.calculate_coverage(prefix)
            cnv_proc = CNVProcessor(args.pon_reference)
            all_log2 = cnv_proc.calculate_log2_ratios(calculator.load_coverage(prefix))
        attach_log2(gene, all_log2, cnv_proc.ref_data)

    out = exon_view.render(gene, args.output, dpi=args.dpi)
    table_path = Path(args.output).with_suffix('.exons.tsv')
    gene.to_frame().to_csv(table_path, sep='\t', index=False)

    s = gene.summary()
    print(f"\n✓ Exon view saved to: {out}")
    print(f"  Per-{gene.label.lower()} table: {table_path}")
    if gene.transcript is not None:
        print(f"  Transcript: {gene.transcript.describe()} [{gene.transcript_reason}]")
    print(f"  {s['n_exons']} {gene.label.lower()}s · median {s['median_depth']:,.0f}× · "
          f"{s['pct_at_min_depth']:.1f}% of bases ≥ {gene.min_depth}×")
    if s['exons_fail'] or s['exons_partial']:
        bad = [f"{e.number}" for e in gene.exons if e.status(gene.min_depth) != 'pass']
        print(f"  Below {gene.min_depth}×: {gene.label.lower()}s {', '.join(bad)}")
    if s['exons_not_targeted']:
        print(f"  Not in capture design: {gene.label.lower()}s "
              f"{', '.join(map(str, s['exons_not_targeted']))}")
    if gene.has_log2:
        vals = [e.log2_ratio for e in gene.exons if e.log2_ratio is not None]
        print(f"  Mean log2 ratio: {np.nanmean(vals):+.2f}")


def visualize_single_gene(args):
    """Visualize a single gene."""
    logging.info(f"Visualizing gene: {args.gene}")

    if getattr(args, 'view', 'exon') == 'exon':
        try:
            _single_exon_view(args)
        except Exception as e:
            logging.error(f"Failed to visualize gene: {e}")
            sys.exit(1)
        return

    try:
        # Initialize annotation processor
        annotation_proc = AnnotationProcessor(args.annotation)
        
        # Extract gene region
        gene_region = None
        filtered = annotation_proc.get_gene_regions(args.gene)
        
        if filtered:
            gene_region = GenomicRegion(
                chrom=filtered[0].chrom,
                start=min(int(f.start) for f in filtered),
                end=max(int(f.end) for f in filtered)
            )
        
        if not gene_region:
            raise ValueError(f"Gene {args.gene} not found in annotation file")
        
        logging.info(f"Gene region: {gene_region}")
        
        # Calculate coverage
        calculator = CoverageCalculator(
            bam_path=args.bam,
            seq_type=SequencingType.PANEL,
            target_regions=args.annotation,
            reference=args.reference,
            threads=args.threads,
            depth_engine=getattr(args, 'depth_engine', 'auto')
        )
        
        output_prefix = args.output.replace('.png', '_coverage')
        coverage_stats = calculator.calculate_coverage(output_prefix)
        gene_coverage = calculator.get_gene_coverage(output_prefix, args.gene)
        
        # Calculate Log2Ratio if PoN reference is provided
        log2_info = ""
        if hasattr(args, 'pon_reference') and args.pon_reference:
            cnv_proc = CNVProcessor(args.pon_reference)
            # Normalise against the whole sample, then pick the gene's targets:
            # normalising only the gene's rows would cancel a gene-wide deletion.
            all_log2 = cnv_proc.calculate_log2_ratios(calculator.load_coverage(output_prefix))
            gene_coverage = gene_coverage.merge(
                all_log2[['chrom', 'start', 'end', 'log2_ratio', 'est_copy_number']],
                on=['chrom', 'start', 'end'], how='left')
            mean_log2 = gene_coverage['log2_ratio'].mean()
            log2_info = f" (Log2R: {mean_log2:.2f})"
        
        # Create visualization
        visualizer = GenomeVisualizer(dpi=args.dpi)
        
        coverage_file = Path(f"{output_prefix}.regions.bed.gz")
        if coverage_file.exists():
            title = f"{args.gene} Coverage ({gene_coverage['coverage'].mean():.1f}x){log2_info}"
            visualizer.add_coverage_track(
                coverage_file,
                title=title
            )
        
        visualizer.add_coverage_track(args.annotation, title="Target Regions", color="#1F78B4")
        
        visualizer.plot(region=gene_region, output=args.output, width=40, height_per_track=2)
        
        print(f"\n✓ Visualization saved to: {args.output}")
        print(f"  Mean coverage: {gene_coverage['coverage'].mean():.1f}x")
        print(f"  Regions: {len(gene_coverage)}")
        
    except Exception as e:
        import traceback
        logging.error(f"Failed to visualize gene: {e}")
        traceback.print_exc()
        sys.exit(1)


def visualize_batch(args):
    """Visualize multiple genes in batch mode."""
    # Parse gene list
    if args.genes_file:
        with open(args.genes_file) as f:
            genes = [line.strip() for line in f if line.strip()]
    else:
        genes = [g.strip() for g in args.genes.split(',')]
    
    logging.info(f"Batch processing {len(genes)} genes")
    
    try:
        processor = BatchProcessor(
            bam_path=args.bam,
            annotation_path=args.annotation,
            output_dir=args.output_dir,
            reference=args.reference,
            threads=args.threads,
            dpi=args.dpi,
            depth_engine=args.depth_engine,
            plot_workers=args.plot_workers,
            view=args.view,
            output_format=args.format,
            min_depth=args.min_depth,
            min_exon_length=args.min_exon_length,
            transcripts=args.transcripts,
            transcript_ids=[t.strip() for t in args.transcript.split(',')] if args.transcript else None,
            region=args.region,
            padding=args.padding,
        )
        
        results = processor.process_genes(genes, parallel=not args.no_parallel)
        processor.generate_summary_report(results)
        
        successful = sum(1 for r in results if r['status'] == 'success')
        failed = len(results) - successful
        
        print(f"\n✓ Batch processing complete!")
        print(f"  Successful: {successful}")
        print(f"  Failed: {failed}")
        print(f"  Output directory: {args.output_dir}")
        
    except Exception as e:
        logging.error(f"Batch processing failed: {e}")
        sys.exit(1)


def visualize_chromosome(args):
    """Visualize an entire chromosome."""
    logging.info(f"Visualizing chromosome: {args.chromosome}")
    
    try:
        # For chromosome visualization, we'll use the annotation file to show target regions
        # but calculate coverage across the whole chromosome with larger windows
        calculator = CoverageCalculator(
            bam_path=args.bam,
            seq_type=SequencingType.PANEL,  # Use PANEL to work with target regions
            target_regions=args.annotation,
            reference=args.reference,
            threads=args.threads,
            depth_engine=getattr(args, 'depth_engine', 'auto')
        )
        
        output_prefix = args.output.replace('.png', '_coverage')
        coverage_stats = calculator.calculate_coverage(output_prefix)
        
        # Create visualization
        visualizer = GenomeVisualizer(dpi=args.dpi)
        
        coverage_file = Path(f"{output_prefix}.regions.bed.gz")
        # Accept '-c X' for a BED that says 'chrX', and the reverse
        chromosome = resolve_contig(args.chromosome,
                                    calculator.load_coverage(output_prefix)['chrom'].astype(str).unique())
        if chromosome is None:
            raise ValueError(f"No targets on chromosome {args.chromosome} in {args.annotation}")
        if coverage_file.exists():
            visualizer.add_coverage_track(
                coverage_file,
                title=f"{args.chromosome} Coverage ({coverage_stats.get('mean_coverage', 0):.1f}x)"
            )
        
        # Add annotation track to show target regions
        visualizer.add_coverage_track(args.annotation, title="Target Regions", color="#1F78B4")
        
        visualizer.plot_chromosome(chromosome, output=args.output, width=60, height_per_track=2)
        
        print(f"\n✓ Chromosome visualization saved to: {args.output}")
        print(f"  Mean coverage: {coverage_stats.get('mean_coverage', 0):.1f}x")
        
    except Exception as e:
        import traceback
        logging.error(f"Failed to visualize chromosome: {e}")
        traceback.print_exc()
        sys.exit(1)


def analyze_chromosome_coverage(args):
    """Analyze coverage across all chromosomes to detect deletions."""
    logging.info(f"Analyzing chromosome-level coverage")
    
    try:
        # Parse BAM files
        if hasattr(args, 'bams') and args.bams:
            bam_files = args.bams
        elif hasattr(args, 'bams_file') and args.bams_file:
            with open(args.bams_file) as f:
                bam_files = [line.strip() for line in f if line.strip()]
        else:
            bam_files = [args.bam]
        
        logging.info(f"Processing {len(bam_files)} BAM file(s)")
        
        # Create output directory
        output_dir = Path(args.output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        
        # Analyze each BAM file
        results = []
        for bam_file in bam_files:
            bam_path = Path(bam_file)
            sample_id = bam_path.stem.replace('_deduped', '').replace('.bam', '')
            
            logging.info(f"Analyzing: {sample_id}")
            
            # Initialize analyzer
            analyzer = ChromosomeCoverageAnalyzer(
                bam_path=bam_path,
                reference=args.reference,
                threads=args.threads
            )
            
            # Run analysis
            output_prefix = str(output_dir / f"{sample_id}_chromosome")
            result = analyzer.analyze_chromosomes(
                output_prefix=output_prefix,
                sample_id=sample_id
            )
            
            results.append(result)
            
            # Generate text report
            report_path = output_dir / f"{sample_id}_chromosome_report.txt"
            generate_text_report(result, report_path)
            
            # Save summary table
            summary_table = result.get_summary_table()
            table_path = output_dir / f"{sample_id}_chromosome_summary.tsv"
            summary_table.to_csv(table_path, sep='\t', index=False)
            
            logging.info(f"  Karyotype: {result.inferred_karyotype.value}")
            logging.info(f"  Autosomal mean: {result.autosomal_mean:.2f}x")
            if result.deletions:
                logging.warning(f"  Deletions: {', '.join(result.deletions)}")
        
        # Create visualizations with user-specified dimensions and DPI
        plotter = ChromosomePlotter(width=args.width, height=args.height, dpi=args.dpi)
        
        # Get export formats
        export_formats = args.export_format if hasattr(args, 'export_format') else ['html']
        
        if len(results) == 1:
            # Single sample visualization
            result = results[0]
            
            # Generate plots in all requested formats
            generated_files = []
            
            for fmt in export_formats:
                # DEFAULT: Normalized depth ratio - scientifically validated for WES CNV detection
                if args.plot_type == 'ratio':
                    ratio_path = output_dir / f"{result.sample_id}_normalized_ratio.{fmt}"
                    plotter.plot_normalized_depth_ratio(result, output=str(ratio_path))
                    generated_files.append(('Normalized depth ratio (RECOMMENDED)', ratio_path))
                
                # Two-panel clinical report for comprehensive WES analysis
                elif args.plot_type == 'clinical':
                    clinical_path = output_dir / f"{result.sample_id}_clinical_report.{fmt}"
                    plotter.plot_clinical_report(result, output=str(clinical_path))
                    generated_files.append(('Clinical report (two-panel WES)', clinical_path))
                
                # QC metric: coverage breadth (% covered vs expected for WES)
                elif args.plot_type == 'qc-breadth':
                    qc_path = output_dir / f"{result.sample_id}_coverage_breadth_qc.{fmt}"
                    plotter.plot_coverage_breadth_qc(result, output=str(qc_path))
                    generated_files.append(('Coverage breadth QC (WES data quality)', qc_path))
                
                # Legacy visualization (deprecated, kept for backward compatibility)
                elif args.plot_type == 'legacy':
                    legacy_path = output_dir / f"{result.sample_id}_chromosome_tracks_legacy.{fmt}"
                    plotter.plot_chromosome_tracks(result, output=str(legacy_path))
                    generated_files.append(('DEPRECATED: Legacy tracks (not clinically validated)', legacy_path))
                
                # Generate all plot types if requested
                if args.all_plots:
                    # Normalized ratio
                    ratio_path = output_dir / f"{result.sample_id}_normalized_ratio.{fmt}"
                    plotter.plot_normalized_depth_ratio(result, output=str(ratio_path))
                    generated_files.append(('Normalized depth ratio', ratio_path))
                    
                    # Clinical report
                    clinical_path = output_dir / f"{result.sample_id}_clinical_report.{fmt}"
                    plotter.plot_clinical_report(result, output=str(clinical_path))
                    generated_files.append(('Clinical report (two-panel)', clinical_path))
                    
                    # Bar plot with ratios
                    bar_path = output_dir / f"{result.sample_id}_chromosome_coverage.{fmt}"
                    plotter.plot_single_sample(result, output=str(bar_path))
                    generated_files.append(('Bar chart (depth ratios)', bar_path))
                    
                    # QC breadth metric
                    qc_path = output_dir / f"{result.sample_id}_coverage_breadth_qc.{fmt}"
                    plotter.plot_coverage_breadth_qc(result, output=str(qc_path))
                    generated_files.append(('Coverage breadth QC', qc_path))
            
            print(f"\n✓ Chromosome analysis complete for {result.sample_id}")
            print(f"  Karyotype: {result.inferred_karyotype.value}")
            print(f"  Autosomal mean coverage: {result.autosomal_mean:.2f}x")
            
            if result.deletions:
                print(f"  ⚠️  DELETIONS DETECTED: {', '.join(result.deletions)}")
            
            print(f"\nGenerated plots ({', '.join(export_formats)} format{'s' if len(export_formats) > 1 else ''}):")
            for desc, path in generated_files:
                print(f"  {desc}: {path}")
            
            print(f"\nAdditional outputs:")
            print(f"  Text report: {output_dir / f'{result.sample_id}_chromosome_report.txt'}")
            print(f"  Summary table: {output_dir / f'{result.sample_id}_chromosome_summary.tsv'}")
            
            if 'png' in export_formats or 'pdf' in export_formats or 'svg' in export_formats:
                print(f"\n📊 Publication-ready figures generated at {args.dpi} DPI")
            
        else:
            # Multi-sample comparison
            comparison_path = output_dir / "chromosome_comparison.html"
            plotter.plot_comparison(results, output=str(comparison_path))
            
            heatmap_path = output_dir / "chromosome_heatmap.html"
            plotter.plot_heatmap(results, output=str(heatmap_path))
            
            # Combined comparison table
            analyzer_temp = ChromosomeCoverageAnalyzer(bam_files[0])
            comparison_table = analyzer_temp.compare_samples(results)
            comparison_table_path = output_dir / "chromosome_comparison.tsv"
            comparison_table.to_csv(comparison_table_path, sep='\t', index=False)
            
            print(f"\n✓ Chromosome analysis complete for {len(results)} samples")
            print(f"\nOutput files:")
            print(f"  Comparison plot: {comparison_path}")
            print(f"  Heatmap: {heatmap_path}")
            print(f"  Comparison table: {comparison_table_path}")
            
            # Summary of findings
            print(f"\nFindings summary:")
            for result in results:
                status = "✓ Normal" if not result.deletions else f"⚠️  Deletions: {', '.join(result.deletions)}"
                print(f"  {result.sample_id}: {result.inferred_karyotype.value} - {status}")
        
    except Exception as e:
        import traceback
        logging.error(f"Chromosome coverage analysis failed: {e}")
        traceback.print_exc()
        sys.exit(1)


def generate_text_report(result, output_path: Path):
    """Generate human-readable text report with ASCII visualization."""
    with open(output_path, 'w') as f:
        f.write("=" * 80 + "\n")
        f.write(f"CHROMOSOME COVERAGE ANALYSIS REPORT\n")
        f.write("=" * 80 + "\n\n")
        
        f.write(f"Sample ID: {result.sample_id}\n")
        f.write(f"Inferred Karyotype: {result.inferred_karyotype.value}\n")
        f.write(f"Autosomal Mean Coverage: {result.autosomal_mean:.2f}x\n\n")
        
        if result.deletions:
            f.write("⚠️  DELETIONS DETECTED:\n")
            for chrom in result.deletions:
                f.write(f"   - {chrom}\n")
            f.write("\n")
        
        if result.warnings:
            f.write("Warnings:\n")
            for warning in result.warnings:
                f.write(f"   - {warning}\n")
            f.write("\n")
        
        f.write("-" * 80 + "\n")
        f.write("CHROMOSOME COVERAGE DETAILS\n")
        f.write("-" * 80 + "\n\n")
        
        # Get max coverage for scaling
        max_cov = max(cov.mean_coverage for cov in result.chromosomes.values())
        
        # Print each chromosome
        chromosomes = sorted(result.chromosomes.keys(), 
                           key=ChromosomeAnalysisResult._sort_chromosomes)
        
        f.write(f"{'Chromosome':<12} {'Coverage':>10} {'Ratio':>8} {'Status':<20} {'Visual':>40}\n")
        f.write("-" * 90 + "\n")
        
        for chrom in chromosomes:
            cov = result.chromosomes[chrom]
            
            # Generate ASCII bar
            bar = ChromosomePlotter.generate_ascii_bar(cov.mean_coverage, max_cov, width=40)
            
            # Status symbol
            status_symbol = {
                'normal': '✓',
                'reduced': '⚠',
                'deleted': '✗',
                'elevated': '↑',
                'partial': '◐',
                'not_sequenced': '○'
            }.get(cov.status.value, ' ')
            
            # Add percent covered info for partial chromosomes
            status_str = cov.status.value
            if cov.status.value == 'partial':
                status_str = f"{cov.status.value} ({cov.percent_covered:.1f}%)"
            elif cov.status.value == 'not_sequenced':
                status_str = "not seq."
            
            f.write(f"{chrom:<12} {cov.mean_coverage:>9.2f}x "
                   f"{cov.normalized_ratio:>7.3f} "
                   f"{status_symbol} {status_str:<18} {bar}\n")
        
        f.write("\n")
        f.write("-" * 80 + "\n")
        f.write("INTERPRETATION\n")
        f.write("-" * 80 + "\n\n")
        
        # Provide interpretation
        if result.inferred_karyotype.value.startswith("XY"):
            f.write("Sample appears to be male (XY karyotype)\n")
        elif result.inferred_karyotype.value.startswith("XX"):
            f.write("Sample appears to be female (XX karyotype)\n")
        elif result.inferred_karyotype.value == "X0 (Turner syndrome)":
            f.write("Sample shows X0 pattern consistent with Turner syndrome\n")
        elif "Klinefelter" in result.inferred_karyotype.value:
            f.write("Sample shows XXY pattern consistent with Klinefelter syndrome\n")
        
        if result.deletions:
            f.write(f"\n⚠️  {len(result.deletions)} chromosome(s) show deletion pattern:\n")
            for chrom in result.deletions:
                cov = result.chromosomes[chrom]
                f.write(f"   {chrom}: Coverage is {cov.normalized_ratio:.1%} of autosomal mean\n")
                f.write(f"          This indicates likely deletion or loss of this chromosome\n")
        
        f.write("\n" + "=" * 80 + "\n")


def _add_transcript_args(parser, batch: bool):
    """Options for numbering exons by a reporting transcript (exon view)."""
    g = parser.add_argument_group(
        'transcript numbering (exon view)',
        'Number exons as in a reference transcript (MANE Select by default) and report '
        'positions in HGVS c. notation. Used automatically when ANNOTATION is a GTF; with a '
        'capture BED as ANNOTATION, pass --transcripts and the BED is shown as design coverage.')
    g.add_argument('--transcripts', metavar='GTF',
                   help='GTF with transcript models (MANE, RefSeq or GENCODE; .gtf or .gtf.gz)')
    g.add_argument('--transcript', metavar='ID',
                   help=('Transcript ID(s), comma-separated, used instead of the automatic choice '
                         '(version optional)') if batch else
                        'Transcript ID to use instead of the automatic choice (version optional), '
                        'e.g. NM_007294.4')
    g.add_argument('--region', choices=['cds', 'exon'], default='cds',
                   help='cds: coding part of each exon, UTR-only exons dropped (default); '
                        'exon: whole exons')
    g.add_argument('--padding', type=int, default=0, metavar='BP',
                   help='Intronic flank added to each exon, e.g. 20 for splice sites (default: 0)')


def main():
    """Main entry point for ExScope CLI."""
    parser = argparse.ArgumentParser(
        description="ExScope: Genomic Visualization Tool with Established Algorithms",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Exon view of one gene (PNG/PDF/SVG, or .html for interactive)
  exscope single sample.bam targets.bed -g BRCA1 -o brca1.png
  exscope single sample.bam targets.bed -g BRCA1 -o brca1.html --min-depth 30

  # Batch: one exon view per gene plus a combined exon_coverage.tsv
  exscope batch sample.bam targets.bed -g "BRCA1,BRCA2,TP53" -d output/
  exscope batch sample.bam targets.bed --genes-file genes.txt -d output/ --format html

  # Low-memory machines: stream depth with samtools, plot one gene at a time
  exscope batch sample.bam targets.bed -g BRCA1,BRCA2 -d output/ --depth-engine bedcov --plot-workers 1

  # Previous pyGenomeTracks plot
  exscope single sample.bam targets.bed -g BRCA1 -o brca1.png --view tracks

  # Whole chromosome
  exscope chromosome sample.bam targets.bed -c chr17 -o chr17.png

  # Sex check / whole-chromosome aneuploidy screen
  exscope chromosome-coverage sample.bam -d chr_output/
  exscope chromosome-coverage --bams sample1.bam sample2.bam -d comparison/

  # Experimental: Pool of Normals, then log2 ratios
  exscope reference targets.bed --bams-file normals.txt -o pon.cnn
  exscope single sample.bam targets.bed -g BRCA1 -o brca1.png --pon-reference pon.cnn
  exscope segment sample.bam targets.bed --pon-reference pon.cnn -o profile.html
        """
    )
    
    parser.add_argument("-v", "--version", action="version", version=f"ExScope {__version__}")
    parser.add_argument("--verbose", action="store_true", help="Enable verbose logging")
    
    subparsers = parser.add_subparsers(dest='command', help='Command to execute')
    subparsers.required = True
    
    # Reference (PoN) building
    ref_parser = subparsers.add_parser('reference', help='[experimental] Build a Pool of Normals (PoN) reference')
    ref_parser.add_argument('annotation', help='Target BED file (exome/panel)')
    ref_group = ref_parser.add_mutually_exclusive_group(required=True)
    ref_group.add_argument('--bams', nargs='+', help='List of normal BAM/CRAM files')
    ref_group.add_argument('--bams-file', help='File containing BAM file paths')
    ref_parser.add_argument('-o', '--output', required=True, help='Output reference path (.cnn)')
    ref_parser.add_argument('--reference', help='Reference genome FASTA (for CRAM)')
    ref_parser.add_argument('--threads', type=int, default=4, help='Number of threads')
    ref_parser.add_argument('--depth-engine', choices=['auto', 'mosdepth', 'bedcov'], default='auto',
                     help='Depth backend: mosdepth (fast, ~1-2 GB RAM), bedcov (low memory), auto (by free RAM)')
    ref_parser.set_defaults(func=build_reference)
    
    # CNV Segmentation
    seg_parser = subparsers.add_parser('segment', help='[experimental] Log2 ratios vs a PoN, segmentation and genome-wide profile')
    seg_parser.add_argument('bam', help='Input BAM/CRAM file')
    seg_parser.add_argument('annotation', help='Target BED file')
    seg_parser.add_argument('--pon-reference', required=True, help='PoN reference file (.cnn)')
    seg_parser.add_argument('-o', '--output', required=True, help='Output HTML plot path')
    seg_parser.add_argument('--reference', help='Reference genome FASTA')
    seg_parser.add_argument('--threads', type=int, default=4, help='Number of threads')
    seg_parser.add_argument('--depth-engine', choices=['auto', 'mosdepth', 'bedcov'], default='auto',
                     help='Depth backend: mosdepth (fast, ~1-2 GB RAM), bedcov (low memory), auto (by free RAM)')
    seg_parser.set_defaults(func=run_segmentation)
    
    # Single gene visualization
    single_parser = subparsers.add_parser('single', help='Exon view (or genomic tracks) of one gene')
    single_parser.add_argument('bam', help='Input BAM/CRAM file')
    single_parser.add_argument('annotation', help='Annotation file (BED/GTF/GFF)')
    single_parser.add_argument('-g', '--gene', required=True, help='Gene name to visualize')
    single_parser.add_argument('-o', '--output', required=True, help='Output file (.png/.pdf/.svg, or .html for the interactive exon view)')
    single_parser.add_argument('--pon-reference', help='Pool of Normals reference file (.cnn) for Log2R calculation')
    single_parser.add_argument('--reference', help='Reference genome FASTA (for CRAM)')
    single_parser.add_argument('--dpi', type=int, default=100, help='Image resolution (default: 100)')
    single_parser.add_argument('--threads', type=int, default=4, help='Number of threads (default: 4)')
    single_parser.add_argument('--depth-engine', choices=['auto', 'mosdepth', 'bedcov'], default='auto',
                     help='Depth backend: mosdepth (fast, ~1-2 GB RAM), bedcov (low memory), auto (by free RAM)')
    single_parser.add_argument('--view', choices=['exon', 'tracks'], default='exon',
                     help='exon: collapsed-intron exon view (default); tracks: genomic pyGenomeTracks plot')
    single_parser.add_argument('--min-depth', type=int, default=DEFAULT_MIN_DEPTH,
                     help=f'Depth threshold for flagging bases/exons (default: {DEFAULT_MIN_DEPTH})')
    single_parser.add_argument('--min-exon-length', type=int, default=DEFAULT_MIN_EXON_LENGTH,
                     help='Drop annotation pieces shorter than this after merging (default: '
                          f'{DEFAULT_MIN_EXON_LENGTH} bp)')
    _add_transcript_args(single_parser, batch=False)
    single_parser.set_defaults(func=visualize_single_gene)
    
    # Batch processing
    batch_parser = subparsers.add_parser('batch', help='Exon views and a coverage table for many genes')
    batch_parser.add_argument('bam', help='Input BAM/CRAM file')
    batch_parser.add_argument('annotation', help='Annotation file (BED/GTF/GFF)')
    batch_group = batch_parser.add_mutually_exclusive_group(required=True)
    batch_group.add_argument('-g', '--genes', help='Comma-separated list of genes')
    batch_group.add_argument('--genes-file', help='File containing gene names (one per line)')
    batch_parser.add_argument('-d', '--output-dir', required=True, help='Output directory')
    batch_parser.add_argument('--reference', help='Reference genome FASTA (for CRAM)')
    batch_parser.add_argument('--dpi', type=int, default=100, help='Image resolution (default: 100)')
    batch_parser.add_argument('--threads', type=int, default=4, help='Number of parallel processes (default: 4)')
    batch_parser.add_argument('--no-parallel', action='store_true', help='Disable parallel processing')
    batch_parser.add_argument('--depth-engine', choices=['auto', 'mosdepth', 'bedcov'], default='auto',
                     help='Depth backend: mosdepth (fast, ~1-2 GB RAM), bedcov (low memory), auto (by free RAM)')
    batch_parser.add_argument('--plot-workers', type=int, default=None,
                              help='Concurrent plotting processes (default: fit to free RAM)')
    batch_parser.add_argument('--view', choices=['exon', 'tracks'], default='exon',
                     help='exon: collapsed-intron exon view (default); tracks: genomic pyGenomeTracks plot')
    batch_parser.add_argument('--min-depth', type=int, default=DEFAULT_MIN_DEPTH,
                     help=f'Depth threshold for flagging bases/exons (default: {DEFAULT_MIN_DEPTH})')
    batch_parser.add_argument('--min-exon-length', type=int, default=DEFAULT_MIN_EXON_LENGTH,
                     help='Drop annotation pieces shorter than this after merging (default: '
                          f'{DEFAULT_MIN_EXON_LENGTH} bp)')
    batch_parser.add_argument('--format', choices=['png', 'pdf', 'svg', 'html'], default='png',
                              help='Exon view output format (default: png)')
    _add_transcript_args(batch_parser, batch=True)
    batch_parser.set_defaults(func=visualize_batch)
    
    # Chromosome visualization
    chr_parser = subparsers.add_parser('chromosome', help='Visualize entire chromosome')
    chr_parser.add_argument('bam', help='Input BAM/CRAM file')
    chr_parser.add_argument('annotation', help='Annotation file (BED/GTF/GFF)')
    chr_parser.add_argument('-c', '--chromosome', required=True, help='Chromosome name (e.g., chr17)')
    chr_parser.add_argument('-o', '--output', required=True, help='Output file (PNG/SVG/PDF)')
    chr_parser.add_argument('--reference', help='Reference genome FASTA (for CRAM)')
    chr_parser.add_argument('--dpi', type=int, default=100, help='Image resolution (default: 100)')
    chr_parser.add_argument('--threads', type=int, default=4, help='Number of threads (default: 4)')
    chr_parser.add_argument('--depth-engine', choices=['auto', 'mosdepth', 'bedcov'], default='auto',
                     help='Depth backend: mosdepth (fast, ~1-2 GB RAM), bedcov (low memory), auto (by free RAM)')
    chr_parser.set_defaults(func=visualize_chromosome)
    
    # Chromosome coverage analysis (deletion detection)
    chr_cov_parser = subparsers.add_parser('chromosome-coverage', 
                                           help='Chromosome-level depth ratios: sex check and whole-chromosome aneuploidy screen')
    chr_cov_parser.add_argument('bam', nargs='?', help='Input BAM/CRAM file (single sample mode)')
    bam_group = chr_cov_parser.add_mutually_exclusive_group()
    bam_group.add_argument('--bams', nargs='+', help='Multiple BAM files for comparison')
    bam_group.add_argument('--bams-file', help='File containing BAM file paths (one per line)')
    chr_cov_parser.add_argument('-d', '--output-dir', required=True, help='Output directory')
    chr_cov_parser.add_argument('--reference', help='Reference genome FASTA (for CRAM)')
    
    # Visualization type selection
    chr_cov_parser.add_argument('--plot-type', 
                               choices=['ratio', 'clinical', 'qc-breadth', 'legacy'],
                               default='ratio',
                               help='''Visualization type (default: ratio):
  ratio      - Normalized depth ratio (chromosome / autosomal mean) - RECOMMENDED for CNV detection
  clinical   - Two-panel report: ratio (top) + absolute depth (bottom) - comprehensive WES analysis
  qc-breadth - Coverage breadth QC metric (actual%% / expected%% for WES) - data quality only
  legacy     - DEPRECATED log-scaled tracks (not clinically validated)''')
    
    chr_cov_parser.add_argument('--all-plots', action='store_true', 
                               help='Generate all plot types (overrides --plot-type). Includes: normalized ratio, clinical report, bar chart, and QC breadth.')
    chr_cov_parser.add_argument('--dpi', type=int, default=300, help='Image resolution for publication (default: 300)')
    chr_cov_parser.add_argument('--threads', type=int, default=1, help='Number of threads (default: 1, max: 2)')
    chr_cov_parser.add_argument('--export-format', nargs='+', 
                               choices=['html', 'png', 'pdf', 'svg'],
                               default=['html'],
                               help='Output format(s) for plots (default: html). Use multiple for publication: --export-format html png pdf')
    chr_cov_parser.add_argument('--width', type=int, default=1400, help='Plot width in pixels (default: 1400)')
    chr_cov_parser.add_argument('--height', type=int, default=800, help='Plot height in pixels (default: 800)')
    chr_cov_parser.set_defaults(func=analyze_chromosome_coverage)
    
    args = parser.parse_args()
    
    # Setup logging
    setup_logging(args.verbose)
    
    # Execute command
    args.func(args)


if __name__ == "__main__":
    main()
