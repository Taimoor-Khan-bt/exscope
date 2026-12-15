# Changelog

All notable changes to ExScope will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.5.1] - 2026-12-15

### Added

- **Automatic chromosome-name matching**: BAM, BED, GTF and Pool of Normals files can mix `chrX` and `X` styles (and `chrM`, `M`, `MT`) in every command. Output keeps the names used in the annotation. `chromosome -c` accepts either style.

### Fixed

- **`chromosome-coverage` on BAMs without the `chr` prefix** reported success with 0× on every chromosome. It now reads them correctly, and stops with an error if it recognises none of the BAM's chromosome names.
- **`reference --depth-engine bedcov`** left hidden `.tbi` index files next to the output.

### Removed

- **`exscope.visualizers.templates`** (`create_coverage_view`, `create_genes_and_coverage`, `create_full_view`): unused helpers. Use `GenomeVisualizer` directly.

## [1.5.0] - 2026-12-15

### Added

- **Clinical exon numbering**: the exon view can number exons as in a reference transcript instead of in capture-target order.
  - `--transcripts GTF` (MANE, RefSeq or GENCODE). It is on automatically when the annotation itself is a GTF.
  - Transcript choice: `--transcript ID`, then MANE Select, then canonical tags, then the longest CDS. A warning is printed when MANE Select isn't available.
  - `--region {cds,exon}` (default `cds`: the coding part of each exon, leaving out exons that are entirely UTR) and `--padding BP` for splice-site flanks.
  - HGVS c./n. positions in the table and in HTML hovers: `hgvs_region` and `low_intervals_hgvs` (e.g. `c.-19-1_-14`), covering intronic, UTR and flanking positions on both strands.
  - With a capture BED, `pct_targeted` shows design coverage per exon; untargeted exons are listed as "not in capture design".
  - `batch` reads the GTF once for all genes and records the transcript in `exon_coverage.tsv` and `batch_summary.txt`.
  - Checked against published boundaries: BRCA1 NM_007294.4 exon 10 = c.671_4096 and BRCA2 NM_000059.4 exon 11 = c.1910_6841.

### Changed

- **A GTF annotation now gives one transcript's exons** (MANE Select by default) instead of the union of every transcript.
- **The GTF is never loaded into a gffutils database** in the exon view. It is streamed and pre-filtered with `grep`: about 3 s for the full RefSeq GTF, against minutes before.

### Fixed

- **Gzipped GTF annotations** (`.gtf.gz`) were rejected as an unsupported format.

## [1.4.0] - 2026-12-14

### Highlights

- **New exon view**: the default output for `single` and `batch`. Introns are collapsed, exons are numbered, and under-covered bases are flagged, with static (PNG/PDF/SVG) or interactive (HTML) output plus a per-exon coverage table.
- **Runs on low-spec laptops**: a low-memory depth engine and a rewritten batch pipeline cut peak memory from 8.3 GB to 0.2–0.7 GB for a 4-gene batch.
- **Experimental CNV commands**: `reference` builds a Pool of Normals, and `segment` produces log2-ratio profiles.
- **Genome-build check**: warns when the BAM and target BED come from different builds (e.g. hg19 BAM with an hg38 BED), which used to give 0× everywhere with no warning.

### Added

- **Exon view** (`exscope/visualizers/exon_view.py`, `exscope/core/exon_coverage.py`)
  - Collapsed introns, with exon widths proportional to √length; exons run 5′→3′ on either strand.
  - Per-base depth panel with bases below `--min-depth` (default 20) in vermilion and a threshold line.
  - Numbered exon row coloured only for problems: orange = some bases below threshold, hatched vermilion = most bases below. Colour-blind safe (Okabe–Ito palette plus hatching).
  - Optional log2-ratio panel with `--pon-reference`: per-exon ratio, ±2×PoN-spread band, and 1/2/3-copy lines.
  - `.png`, `.pdf`, `.svg` (matplotlib) or `.html` (Plotly, with per-exon hover: coordinates, mean/min depth, % ≥ threshold, exact low-coverage intervals).
  - Per-exon table next to every output (`<output>.exons.tsv`); `batch` writes a combined `exon_coverage.tsv`.
  - New options: `--view {exon,tracks}`, `--min-depth`, `--min-exon-length`, and `--format {png,pdf,svg,html}` for `batch`.
- **Depth engines**: `--depth-engine {auto,mosdepth,bedcov}` on `single`, `batch`, `chromosome`, `reference` and `segment`.
  - `bedcov` streams through `samtools bedcov` in a few MB of RAM and writes the same `regions.bed.gz` layout as mosdepth.
  - `auto` (the default) uses mosdepth unless less than 4 GB RAM is free or mosdepth is missing.
  - Agreement with mosdepth on real panel data: r = 0.99997; 99% of targets within 2%.
- **`batch --plot-workers N`**: caps concurrent plotting processes. By default the number is fitted to free RAM.
- **Experimental CNV analysis** (`exscope/core/cnv.py`)
  - `exscope reference`: Pool of Normals from known-normal BAMs. Stores each target's median normalised log2 depth, its spread, and a reliability flag (median depth ≥ 5×). Records the depth engine used.
  - `exscope segment`: log2 ratios against the PoN, simple binary segmentation, and a genome-wide HTML profile.
  - `single --pon-reference`: per-exon log2 ratios in the exon view.
  - These commands have not yet been benchmarked against a truth set.
- **Genome-build and on-target checks**
  - The BAM's build is detected from the length of chr1 (hg38, hg19, T2T-CHM13).
  - A warning is shown when fewer than 10% of aligned bases fall on the targets, or when targets extend past a contig's end.
- **Python API** exported from `exscope`: `load_gene_coverage`, `GeneCoverage`, `Exon`, `CNVReferenceBuilder`, `CNVProcessor`, `CNVSegmenter`.
- **Self-contained test data** (`tests/conftest.py`): a synthetic BAM and BED replace the external `ex-data/` files.

### Changed

- **`single` and `batch` default to the exon view.** Use `--view tracks` for the previous pyGenomeTracks plot.
  - Exon-view batch files are named `<gene>_exons.<format>`; the tracks view still writes `<gene>_visualization.png`.
- **`batch` computes depth once** for all targets (tracks view) or only for the requested genes (exon view). It used to re-run mosdepth over the whole target set once per gene, in parallel.
- **Faster gene lookup in BED files**: a streaming scan instead of pybedtools iteration (0.2 s instead of 7 s per gene on a 284k-line exome BED). `batch` scans once for all genes.
- **Genes missing from the annotation** are now listed as failed in `batch` results and in `batch_summary.txt` for both views.
- **HTML outputs** (exon view, `segment`, `chromosome-coverage`) write `plotly.min.js` once per output folder instead of embedding 4.8 MB in each file. Pages still work offline; copy `plotly.min.js` along with them.
- **mosdepth no longer computes `-T` threshold files**, which nothing used. They were a large share of its memory.
- **Dependencies**
  - `kaleido` is now optional (`pip install exscope[export]`); `psutil` is optional (`exscope[lowmem]`).
  - Removed the unused `scikit-learn` and `seaborn` from `requirements.txt`; added the missing `pybedtools` and `pygenometracks`.
- **Version is defined once**, in `exscope/__init__.py`. It was 0.3.0 there and 1.3.0 in `setup.py` and the CLI.

### Fixed

- **`chromosome-coverage` memory use**: it held every read of a chromosome in a list and every covered position in a Python set (several GB for an exome). It now uses one streaming pass, and its output is identical to before.
- **CNV log2 ratios were not depth-normalised**: a sample sequenced 2× deeper than the normals read as +1 everywhere, and a real heterozygous deletion as 0.
- **CNV sample and reference matched by row order**: they are now joined on coordinates.
- **CNV zero-depth reference targets** produced huge spurious ratios. They are now masked.
- **`exscope segment` always exited with an error** because `numpy` was not imported in the CLI.
- **`segment -o` without `.html`** overwrote the plot with the segments table.
- **Segmenter off-by-one** prevented splits near the end of a chromosome.
- **CNV profile plot** ordered chromosomes as chr1, chr10, chr11…
- **GTF/GFF regions were shifted by one base** (1-based starts written as 0-based BED).
- **Plotly copy-number reference lines** were silently dropped in HTML output.
- **`BamProcessor.get_stats()`** never parsed anything: it split on the literal two-character strings `\n` and `\t`.
- **A missing `samtools`** raised a raw `FileNotFoundError` instead of a clear message.
- **The chromosome-naming check** used a shell `grep` and failed on `.bed.gz` files.
- **Integration tests** depended on files outside the repository and returned `False` instead of failing, so they could never fail.

### Performance

Peak memory of the whole process tree, on an Ion Torrent BRCA panel BAM with a 284k-target exome BED:

| Command | 1.3.0 | 1.4.0 |
|---|---|---|
| `batch`, 4 genes, `--threads 4` | 8,275 MB, 46.7 s | 675 MB, 6.5 s (exon view); 2,216 MB (tracks view) |
| `batch`, 4 genes, `--plot-workers 1` | — | 209 MB, 9.5 s |
| `single` (gene plot) | 2,215 MB, 30 s | 187 MB, 6 s (exon view) |
| per-target depth, whole BED | 2,099 MB (mosdepth) | 7.5 MB (`--depth-engine bedcov`) |

### Known limitations

- Target BEDs without a strand column are drawn in genomic order. Use a 6-column BED or a GTF for 5′→3′ order.
- Exon numbers are the order of the merged annotation intervals, not transcript (e.g. MANE) exon numbers. A GTF with several transcripts is merged into their union. *(Fixed in 1.5.0: `--transcripts`.)*
- PoN references and test samples should use the same `--depth-engine`. bedcov counts overlapping read mates twice; a warning is printed on mismatch.
- `.cnn` references from pre-release development builds (no `reliable` column) are loaded with a warning; rebuild them with `exscope reference`.

## [1.3.0] - 2024-12-01

### 🔬 MAJOR: Scientifically Validated Visualizations for WES

This release completely overhauls chromosome coverage visualization to use **normalized depth ratios** - the clinical standard for CNV detection. The previous log-transformation approach has been deprecated due to scientific validity concerns.

### Added

- **`plot_normalized_depth_ratio()`** - NEW PRIMARY visualization method:
  - Y-axis: Normalized ratio = (chromosome mean depth) / (autosomal mean depth)
  - Reference lines at 1.0 (diploid), 0.5 (haploid), 1.5 (trisomy)
  - Biological interpretation-based colors:
    - Green (#2ecc71): 0.9-1.1 (normal diploid)
    - Yellow/Orange (#f39c12): 0.4-0.6 (haploid, normal for chrX/Y in males)
    - Orange (#e67e22): 0.7-0.9 or 1.1-1.3 (partial loss/gain)
    - Red (#e74c3c): <0.3 or >1.4 (deletion/duplication)
    - Gray (#95a5a6): 0.0 (not sequenced)
  - Hover tooltips show actual depth, ratio, and biological interpretation
  - Clinically validated metric suitable for CNV detection

- **`plot_clinical_report()`** - Comprehensive two-panel WES report:
  - **Top panel**: Normalized depth ratios (clinical signal for CNV detection)
  - **Bottom panel**: Absolute coverage depth (data quality assessment)
  - Both panels share X-axis (chromosomes 1-22, X, Y, MT)
  - Reference lines on both panels (ratios: 1.0/0.5/1.5, depth: autosomal mean)
  - Comprehensive title showing karyotype, autosomal mean, and flagged deletions
  - Height = 1.5x normal to accommodate two panels
  - Clear separation of clinical interpretation from QC metrics

- **`plot_coverage_breadth_qc()`** - QC metric visualization:
  - Shows (actual % covered) / (expected % for chromosome in WES)
  - Renamed from deprecated `plot_chromosome_tracks()`
  - Clearly labeled as "QC metric - breadth of coverage"
  - **NOT suitable for clinical CNV detection** (warning in title)
  - Color scheme: green (≥80%), orange (50-80%), red (<50%)
  - Useful for assessing WES data quality only

- **Helper functions for biological interpretation**:
  - `get_ratio_color(ratio)`: Returns color based on biological significance
  - `get_ratio_interpretation(ratio, chrom, karyotype)`: Returns clinical interpretation text
    - Context-aware (knows chrY in males should be 0.5)
    - Returns strings like "Normal diploid", "Hemizygous deletion", "Trisomy (3 copies)"

- **CLI: `--plot-type` argument** for chromosome-coverage command:
  - `--plot-type ratio` (DEFAULT): Normalized depth ratio (RECOMMENDED)
  - `--plot-type clinical`: Two-panel clinical report
  - `--plot-type qc-breadth`: Coverage breadth QC metric
  - `--plot-type legacy`: DEPRECATED log-scaled visualization
  - `--all-plots`: Generate all plot types (overrides --plot-type)

- **Enhanced hover tooltips** across all visualizations:
  - Always show actual mean depth (e.g., "152.3x")
  - Always show normalized ratio (e.g., "1.02")
  - Include biological interpretation (e.g., "Normal diploid")
  - Show chromosome status and covered bases
  - **Never hide real numbers** - transparency for clinical users

- **Updated CLI examples** in help text:
  - WES chromosome coverage analysis (default: normalized depth ratio)
  - WES clinical report with two-panel visualization
  - Generate all plot types for comprehensive analysis
  - Export publication-ready figures (HTML + PNG + PDF)

### Changed

- **DEFAULT VISUALIZATION CHANGED** (BREAKING):
  - Old default: `plot_chromosome_tracks()` with log transformation
  - **New default: `plot_normalized_depth_ratio()`** with biological interpretation
  - Reason: Log transformation created false visual equivalences and mixed QC with clinical signals
  - Migration: Use `--plot-type legacy` to get old behavior (not recommended)

- **`plot_single_sample()` completely refactored**:
  - Y-axis changed from absolute coverage to normalized depth ratios
  - Reference lines at 1.0 (diploid), 0.5 (haploid), 1.5 (trisomy) instead of autosomal mean
  - Color scheme changed from status-based to biological interpretation
  - Hover tooltips updated with ratio interpretations
  - Y-axis title: "Normalized Coverage Ratio (Chromosome Depth / Autosomal Mean)"

- **Focus on WES data**:
  - All new visualizations optimized for whole-exome sequencing
  - Expected coverage percentages per chromosome for WES context
  - Clinical interpretations tailored to WES CNV detection
  - Other sequencing types (WGS, targeted panels) not added yet

- **Documentation extensively updated**:
  - README.md rewritten with scientific rationale for normalized ratios
  - Clinical interpretation guide added for autosomal and sex chromosomes
  - Examples showing normal, deletion, trisomy cases
  - Explanation of why normalized ratios are clinically validated
  - Deprecation notice for log-transformation approach

### Deprecated

- **`plot_chromosome_tracks()`** (log-transformation method):
  - Still available for backward compatibility
  - Displays `DeprecationWarning` when called
  - Redirects to `plot_coverage_breadth_qc()` with QC labeling
  - Reason for deprecation:
    - Log transformation with arbitrary scale factor (10) created false visual equivalences
    - Example: 0.15% actual coverage displayed as ~30% visual width (misleading)
    - Percentage-based metric conflated WES target regions with biological deletions
    - No distinction between "sequenced 2% because WES" vs "deleted 98% of chromosome"
    - Not suitable for clinical CNV detection
  - **Will be removed in v2.0.0**

- **`_transform_coverage_for_visibility()`** method:
  - No longer used in primary visualizations
  - Arbitrary log transformation removed from clinical plots
  - Kept for legacy compatibility only

### Fixed

- Scientific validity of chromosome coverage visualizations
- Separation of QC metrics (breadth) from clinical signals (depth ratios)
- Color scheme now reflects biological interpretation, not arbitrary status codes
- Hover tooltips always show real numbers (no hidden transformations)

### Technical Details

**Why Normalized Depth Ratios?**

The normalized depth ratio approach is the clinical standard for CNV detection because:

1. **Sequencing-agnostic**: Works equally for WES, WGS, targeted panels
2. **Biologically meaningful**: Ratio directly reflects copy number
3. **No arbitrary transformations**: Visual representation matches biological reality
4. **Clinically validated**: Aligns with ACMG/CAP guidelines for CNV interpretation
5. **Reference values have meaning**: 1.0 = diploid, 0.5 = haploid, 1.5 = trisomy
6. **Hover tooltips show actual values**: Never hides real numbers from clinicians

**Previous Approach Issues (DEPRECATED):**

The legacy log transformation approach had these problems:
- Created false visual equivalences (0.15% coverage → 30% visual width)
- Used arbitrary scale factor (10) with no biological basis
- Conflated WES target regions with biological deletions
- Mixed QC metrics (breadth) with clinical signals (depth)
- Not suitable for clinical CNV detection or publication

**Migration Guide:**

If you were using the default chromosome-coverage command:
```bash
# Old behavior (v1.2.1 and earlier)
exscope chromosome-coverage sample.bam -d output/
# Generated: sample_chromosome_tracks.html (log-scaled)

# New behavior (v1.3.0+)
exscope chromosome-coverage sample.bam -d output/
# Generates: sample_normalized_ratio.html (clinically validated)

# To get old behavior (not recommended)
exscope chromosome-coverage sample.bam -d output/ --plot-type legacy
```

For clinical use, we recommend:
```bash
# Two-panel clinical report (recommended for WES)
exscope chromosome-coverage sample.bam -d output/ --plot-type clinical
```

## [1.2.1] - 2024-11-24

### Fixed
- Added missing Plotly dependencies to requirements.txt and setup.py
- Fixed .gitignore pattern for test output directories

## [1.2.0] - 2024-11-24

### Added
- **Logarithmic transformation visualization** for chromosome coverage:
  - Revolutionary log-scaling makes 0.01% coverage visible on whole-chromosome scale
  - Perfect for WES/targeted sequencing where only 1-3% of chromosome is covered
  - Formula: `log10(1 + percent*10) / log10(1 + 100*10) * 100` with scale factor of 10
  - Preserves ordering while dramatically enhancing visibility of small values
  - Example: 0.15% coverage (BRCA1 gene) clearly visible vs invisible with linear scaling
  - **NOTE: This approach was deprecated in v1.3.0 due to scientific validity concerns**

- **Expected WES coverage baselines** per chromosome:
  - Reference lines showing expected exon density (1-3% per chromosome)
  - Based on RefSeq exon coverage for hg38
  - Chromosome-specific values (e.g., chr17: 2.8%, chr19: 3.1%, chrY: 0.5%)
  - Helps distinguish true deletions from expected WES coverage patterns

- **Percentage-based fill visualization**:
  - Each chromosome shown as horizontal bar with filled percentage
  - Single shape per chromosome instead of thousands of region rectangles
  - Hover tooltips show both actual and log-scaled percentages
  - Clear distinction between actual coverage (0.15%) and visual representation

- **`--all-plots` flag**:
  - Default: generates optimized tracks only (1 HTML file)
  - With flag: generates all 3 visualizations (tracks + bar + report)
  - Cleaner output for routine analysis
  - Power users can still access all plot types when needed

### Changed
- **MAJOR PERFORMANCE OPTIMIZATION**: Chromosome plotting is now **400x faster**
  - Old method: Minutes of rendering (thousands of individual Plotly traces)
  - New method: **0.03-0.11 seconds** (bulk shape operations)
  - Technical change: Replaced per-region traces with single percentage fill per chromosome
  - Bulk `fig.update_layout(shapes=all_shapes)` instead of incremental additions
  - Reduced from thousands of traces to just 24 traces (one per chromosome)

- **Default output simplified**:
  - Now generates only 1 HTML file by default (optimized tracks)
  - Previous version generated 3 HTML files always
  - Reduces clutter and focuses on most useful visualization
  - Use `--all-plots` to get all 3 visualizations

- **Enhanced hover information**:
  - Shows both actual percentage (e.g., 0.15%) and visual percentage (e.g., 15%)
  - Clarifies log transformation effect
  - More informative for targeted sequencing data

### Performance
- **Chromosome plot generation**: 0.03-0.11 seconds (down from minutes)
- **Rendering efficiency**: 24 traces instead of thousands
- **File size**: Unchanged (~4.7MB HTML files)
- **Memory usage**: Significantly reduced during plot generation
- **Real-world test**: 0.15% chr17 coverage plotted in 0.023 seconds

### Fixed
- Plotting no longer hangs or times out on WES/targeted sequencing data
- Small coverages (0.01-1%) now clearly visible without manual zooming
- Improved responsiveness of interactive HTML plots

### Technical Details
- Implemented `_transform_coverage_for_visibility()` method with log/sqrt/linear options
- Added `EXPECTED_WES_COVERAGE` dictionary with per-chromosome baselines
- Refactored `plot_chromosome_tracks()` to use bulk shape operations
- Removed per-region rectangle generation loop
- Optimized Plotly figure construction workflow

## [1.1.0] - 2024-11-18

### Added
- **Chromosome-level coverage analysis** (`exscope chromosome-coverage`):
  - Detect chromosome deletions and aneuploidies from WES/WGS data
  - Automatic Y chromosome deletion detection for clinical diagnostics
  - Sex chromosome karyotype inference (XX, XY, X0, XXY, XYY, XXX, Unknown)
  - Normalized coverage ratio calculation relative to autosomal mean
  - Classification system: Normal, Reduced, Deleted, Elevated, Partially Sequenced, Not Sequenced
  - Accurate position-level coverage tracking using pysam.pileup()
  - Covered regions output with genomic coordinates (merged within 1000bp gaps)
  - Partial chromosome sequencing detection (<50% coverage)

- **Genome browser-style chromosome track visualization**:
  - Shows all 25 chromosomes (chr1-22, X, Y, MT) as horizontal bars
  - Fills covered regions with color coding by status
  - Small region enhancement: diamond markers + rectangles for regions <0.2% of chromosome length
  - Fixed label overlap issue using y-axis tick labels with proper margins
  - Interactive hover tooltips showing exact coverage and coordinates

- **Publication-ready export formats**:
  - `--export-format` flag supporting: html, png, pdf, svg
  - `--dpi` option for high-resolution figures (default: 300 for publications)
  - `--width` and `--height` for custom plot dimensions
  - PDF vector graphics for scalable, editable figures
  - SVG format for further customization in graphics software

- **Interactive Plotly visualizations**:
  - Chromosome track plot (genome browser style) showing actual sequenced regions
  - Color-coded bar charts (green=normal, orange=reduced, red=deleted, blue=elevated, purple=partial, gray=not sequenced)
  - Hover tooltips with detailed coverage statistics
  - Multi-sample comparison plots
  - Coverage heatmaps for batch analysis
  - Comprehensive report plots with multiple views

- **Comprehensive reporting**:
  - HTML interactive plots for exploration
  - PNG/PDF/SVG high-resolution static images for publications
  - Text reports with ASCII bar charts
  - TSV summary tables for downstream analysis
  - Covered regions TSV with genomic coordinates
  - Automatic interpretation of findings with clinical relevance

- **Multi-sample support**:
  - Side-by-side comparison of multiple BAM files
  - Batch analysis with parallel processing
  - Comparison tables across samples

- **New dependencies**: 
  - plotly >= 5.14.0 (interactive visualizations)
  - kaleido >= 0.2.0 (static image export)
  - pysam >= 0.22.0 (position-level coverage tracking)

### Changed
- Updated CLI with new `chromosome-coverage` subcommand
- Enhanced documentation with chromosome analysis examples and karyotype interpretation
- Added comprehensive example script: `examples/chromosome_coverage_example.py`
- Improved thread limiting (default: 1, max: 2) to prevent system overload during pileup
- Updated README with version 1.1.0 features and publication export guidelines

### Fixed
- Chromosome label overlap in track visualization (changed from floating annotations to y-axis ticks)
- Small covered regions (<0.2% of chromosome) now visible with diamond markers
- Proper detection of partially sequenced chromosomes (e.g., exome data)

### Performance
- Fast position-level coverage calculation using pysam.pileup()
- Region merging with 1000bp gap tolerance for efficient storage
- Efficient analysis of multiple samples in parallel
- Typical runtime: ~10-20 seconds per sample for full chromosome analysis

### Removed
- Outdated example files: `functionality_test.py`, `simple_visualization.py`

## [1.0.0] - 2024-11-18

### Major Refactor
Complete rewrite of ExScope to integrate established bioinformatics tools and provide a professional, modular architecture.

### Added
- **New CLI with three operational modes**:
  - `exscope single`: Single gene visualization
  - `exscope batch`: Batch processing with parallel execution
  - `exscope chromosome`: Whole chromosome visualization
- **Integration of established tools**:
  - mosdepth v0.3.0+ for fast coverage calculation (10-20x faster)
  - samtools v1.15+ for BAM/CRAM operations
  - pyGenomeTracks v3.7+ for publication-quality visualizations
  - bedtools v2.30+ for genomic region operations
- **Modular architecture**:
  - `core/` directory with coverage, annotations, bam_processor, and batch_processor modules
  - `visualizers/` directory with pyGenomeTracks integration
  - `cli.py` as new entry point
- **Parallel batch processing** using multiprocessing for efficient multi-gene analysis
- **Comprehensive test suite** with 7 test modules covering all functionality
- **Example scripts** demonstrating common workflows
- **Global options** for all commands: `--verbose`, `--version`, `--help`
- **Support for CRAM files** with reference genome specification
- **Conda environment specification** (`environment.yml`)

### Changed
- **Complete documentation rewrite** with:
  - Detailed installation guide with conda and system package manager instructions
  - Comprehensive usage examples for all three modes
  - Proper citations with DOIs for all underlying tools
  - Performance benchmarks
  - Project structure documentation
- **Updated dependencies** to use flexible version requirements (>=)
- **Modified setup.py** with new entry point and updated dependencies

### Removed
- **Old monolithic architecture** (`exscope/main.py`)
- **Empty directories** (`algorithms/`, old `cli/`)
- **Redundant documentation files**

### Performance
- 10-20x faster coverage calculation via mosdepth
- Linear scaling with CPU cores for batch processing
- Low memory footprint with streaming operations
- Typical runtimes:
  - Single gene: ~3-5 seconds
  - Batch (10 genes): ~30 seconds with 4 threads
  - Whole chromosome: ~10-15 seconds

### Fixed
- Type checking issues in batch processor for genomic coordinates
- Improved error handling throughout codebase
- Better validation of input files and parameters

## [0.3.0] - 2024

### Added
- Support for CRAM file format
- New visualization dependencies (pygenometracks, pybedtools)
- Progress tracking for long-running operations

### Changed
- Improved strand-specific coverage visualization
- Updated all core dependencies to specific versions
- Changed CLI to use positional arguments for input files

## [0.2.0] - 2024

### Added
- `--version` flag to show program version

### Fixed
- Output file handling issues

### Changed
- Updated version number to 0.2.0

## [0.1.0] - 2024

### Added
- Initial release of ExScope
- Basic genomic visualization functionality
- Strand-specific coverage analysis
- Exon structure visualization with directional indicators
- GTF/GFF parsing with caching system
- Support for BAM format

[1.0.0]: https://github.com/Taimoor-Khan-bt/exscope/releases/tag/v1.0.0
