# ExScope

ExScope turns exome and panel BAM/CRAM files into readable, per-exon coverage reports. It shows which exons are covered, which bases fall below your depth threshold, and, with a Pool of Normals, how each exon's depth compares with normal samples. It runs on ordinary laptops.

![Exon view (simulated data)](docs/images/exon_view_example.png)

*Exon view of a simulated gene. Introns are collapsed, exons are numbered 5′→3′, bases below 20× are shown in vermilion, and exons with gaps are coloured. The bottom panel shows each exon's log2 ratio against a Pool of Normals; exons 7–9 carry a simulated heterozygous deletion.*

## Features

- **Clinical exon numbering.** Exons are numbered as in the reporting transcript (MANE Select by default), and coverage gaps are given in HGVS notation, e.g. `c.4097-20_4185+20`.
- **Exon view** for one gene or many:
  - collapsed introns, numbered exons, per-base depth, flagged low-coverage bases;
  - static PNG/PDF/SVG or interactive HTML (hover for coordinates, depth and the exact low-coverage intervals);
  - a per-exon coverage table for reports.
- **Runs in a few hundred MB of RAM.** A streaming `samtools bedcov` depth engine and a batch pipeline that reads only the genes you ask for (see [Performance](#performance)).
- **Mixed chromosome names.** Files that say `chrX` and files that say `X` work together; no conversion needed.
- **Genome-build check.** Warns when the BAM and BED come from different builds (e.g. hg19 BAM with an hg38 BED) instead of quietly reporting 0×.
- **Chromosome-level screen.** Depth ratios against the autosomal mean, for a sex check and whole-chromosome aneuploidy.
- **Experimental CNV tools.** A Pool of Normals reference, per-exon log2 ratios, segmentation and a genome-wide profile.
- **Built on established tools:** mosdepth, samtools, pysam, pyGenomeTracks and bedtools.

> **Scope.** ExScope is a research tool for coverage QC and visualisation. Its CNV and chromosome-level outputs have **not** been benchmarked against a clinical truth set. Do not use them on their own for diagnostic decisions; confirm findings with an orthogonal method (e.g. MLPA or qPCR).

## Installation

### Prerequisites

| Tool | Version | Purpose |
|------|---------|---------|
| **samtools** | ≥ 1.15 | BAM/CRAM access, low-memory depth engine (`bedcov`) |
| **mosdepth** | ≥ 0.3.0 | Fast depth engine (default when RAM allows) |
| **bedtools** | ≥ 2.30 | Interval operations |

ExScope works if only one of samtools or mosdepth is installed; it picks whichever is available.

#### Conda (recommended)

```bash
conda env create -f environment.yml
conda activate exscope
pip install -e .
```

Or install the tools into an existing environment:

```bash
conda install -c bioconda -c conda-forge samtools mosdepth bedtools
pip install -e .
```

#### Optional extras

```bash
pip install -e ".[export]"   # kaleido: PNG/PDF export of chromosome-level Plotly figures
pip install -e ".[lowmem]"   # psutil: more accurate free-memory detection
pip install -e ".[dev]"      # pytest and linters
```

Check the installation:

```bash
exscope --version
```

## Quick start

```bash
# One gene, static image + per-exon table (brca1.exons.tsv)
exscope single sample.bam targets.bed -g BRCA1 -o brca1.png

# Number exons as in MANE Select; report gaps in c. notation; cover splice sites
exscope single sample.bam targets.bed -g BRCA1 -o brca1.png --transcripts MANE.GRCh38.gtf.gz --padding 20

# Many genes, interactive HTML, plus exon_coverage.tsv for all of them
exscope batch sample.bam targets.bed --genes-file genes.txt -d report/ --format html
```

## Commands

| Command | What it does |
|---|---|
| `single` | Exon view (default) or genomic tracks for one gene |
| `batch` | Exon views and a combined coverage table for many genes |
| `chromosome` | Coverage tracks along a whole chromosome |
| `chromosome-coverage` | Chromosome-level depth ratios: sex check and aneuploidy screen |
| `reference` | *Experimental.* Build a Pool of Normals (`.cnn`) |
| `segment` | *Experimental.* Log2 ratios against a PoN, segmentation, genome-wide profile |

Global options: `--verbose`, `--version`, `--help`. Run `exscope <command> --help` for every option.

### `single`: one gene

```bash
exscope single <BAM> <ANNOTATION> -g <GENE> -o <OUTPUT>
```

- `ANNOTATION` can be a BED (capture targets) or a GTF/GFF (gene models). In BED files the gene is matched against the name column, which may hold several names separated by `;`, `,` or `|`. Numbered names such as `BRCA1_3` also match.
- The output format follows the file extension: `.png`, `.pdf`, `.svg`, or `.html` (interactive).

| Option | Default | Meaning |
|---|---|---|
| `--view {exon,tracks}` | `exon` | `tracks` gives the previous pyGenomeTracks plot in genomic coordinates |
| `--min-depth N` | 20 | Bases below N× are flagged; it also sets each exon's status |
| `--min-exon-length N` | 20 | Annotation pieces shorter than N bp after merging are dropped (e.g. 1-bp variant sites in annotated target BEDs) |
| `--pon-reference FILE` | – | Add a per-exon log2-ratio panel (*experimental*, BED annotation only) |
| `--depth-engine` | `auto` | Depth backend, used for `--pon-reference` and `--view tracks` (see [Low-memory use](#low-memory-use)) |
| `--reference FASTA` | – | Required for CRAM |
| `--dpi`, `--threads` | 100, 4 | Image resolution; threads for depth calculation |

Transcript numbering options (`single` and `batch`) are listed under [Clinical exon numbering](#clinical-exon-numbering).

**Exon status** (exon row and table): **pass** means every base is ≥ threshold. **partial** (orange) means some bases are below it. **fail** (hatched vermilion) means more than half are below it, or the exon has no reads. Exons run 5′→3′ when the strand is known (GTF/GFF or a 6-column BED); otherwise they are drawn in genomic order.

### `batch`: many genes

```bash
exscope batch <BAM> <ANNOTATION> (-g GENE1,GENE2 | --genes-file genes.txt) -d <OUTPUT_DIR>
```

| Option | Default | Meaning |
|---|---|---|
| `--format {png,pdf,svg,html}` | `png` | Exon view format |
| `--view {exon,tracks}` | `exon` | As in `single` |
| `--min-depth`, `--min-exon-length` | 20, 20 | As in `single` |
| `--threads N` | 4 | Upper limit on parallel processes |
| `--plot-workers N` | fitted to free RAM | Fixed number of concurrent plotting processes |
| `--no-parallel` | – | Render one gene at a time |
| `--depth-engine` | `auto` | Used by the tracks view |

Outputs: `<gene>_exons.<format>` per gene, `exon_coverage.tsv` (one row per exon for all genes) and `batch_summary.txt`. Genes not found in the annotation are listed as failed.

### `chromosome`: whole chromosome

```bash
exscope chromosome <BAM> <ANNOTATION> -c chr17 -o chr17.png
```

### `chromosome-coverage`: sex check and aneuploidy screen

```bash
exscope chromosome-coverage <BAM> -d <OUTPUT_DIR>
exscope chromosome-coverage --bams s1.bam s2.bam -d comparison/
```

This computes each chromosome's mean depth over covered bases, divided by the mean of chr1–22. A ratio of about 1.0 means two copies, about 0.5 one copy, and about 1.5 three copies. The sex-chromosome karyotype (XX, XY, X0, XXY, XYY, XXX) is inferred from the chrX and chrY ratios.

- `--plot-type {ratio,clinical,qc-breadth,legacy}`, `--all-plots`: which figures to write. `clinical` adds an absolute-depth panel below the ratios; `qc-breadth` is a data-quality metric only.
- `--export-format html png pdf svg`, `--dpi`, `--width`, `--height`: figure export (PNG/PDF need `.[export]`).
- Outputs: `<sample>_normalized_ratio.html`, `<sample>_chromosome_report.txt`, `<sample>_chromosome_summary.tsv`, `<sample>_covered_regions.tsv`, plus `chromosome_comparison.html` and `chromosome_heatmap.html` for several samples.

Whole-chromosome ratios detect large events (aneuploidy, sex-chromosome karyotype). They cannot detect exon- or gene-level deletions; use the exon view with a PoN for those.

### Experimental: Pool of Normals and log2 ratios

```bash
# 1. Build a reference from known-normal samples (10+ recommended, same capture kit)
exscope reference targets.bed --bams-file normals.txt -o pon.cnn

# 2. Per-exon log2 ratios in the exon view
exscope single sample.bam targets.bed -g BRCA1 -o brca1.png --pon-reference pon.cnn

# 3. Genome-wide profile and segments (profile.html + profile_segments.tsv)
exscope segment sample.bam targets.bed --pon-reference pon.cnn -o profile.html
```

Method:
- Each sample's per-target depth is divided by that sample's median, so sequencing depth cancels out.
- The reference stores the median normalised log2 depth of the normals, its spread, and a reliability flag (median depth ≥ 5×).
- Samples are matched to the reference on coordinates. Ratios are median-centred, and unreliable targets are masked.
- Expected values: 0 for two copies, −1 for one copy, +0.58 for three copies.

Build the reference and analyse samples with the same `--depth-engine`. The segmenter is a simple binary split on mean differences, not full CBS. Benchmarking against a truth set is planned for a later release.

## Clinical exon numbering

By default, exons are numbered in the order of the annotation intervals. For a capture BED, those are the kit's targets, not the exons of any transcript. Reports need the numbering of a reference transcript. In NM_007294.4, the large BRCA1 exon that older literature calls "exon 11" is exon 10, so numbering by targets can point a reader to the wrong exon.

Give ExScope a GTF and it numbers exons as in one transcript:

```bash
exscope single sample.bam targets.bed -g BRCA1 -o brca1.png --transcripts MANE.GRCh38.v1.4.ensembl_genomic.gtf.gz --padding 20
exscope batch  sample.bam targets.bed --genes-file genes.txt -d report/ --transcripts refseq.gtf.gz --padding 20
exscope single sample.bam gencode.gtf.gz -g TP53 -o tp53.png            # a GTF annotation turns this on by itself
```

| Option | Default | Meaning |
|---|---|---|
| `--transcripts GTF` | – | Transcript models: the MANE, RefSeq or GENCODE GTF (`.gtf` or `.gtf.gz`). Used automatically when the annotation is a GTF |
| `--transcript ID` | automatic | Use this transcript, e.g. `NM_007300.4`; the version is optional. For `batch`, give a comma-separated list |
| `--region {cds,exon}` | `cds` | `cds`: the coding part of each exon, leaving out exons that are entirely UTR. `exon`: whole exons |
| `--padding BP` | 0 | Intronic flank added to each exon; 20 covers the splice sites. Flanks of neighbouring exons never overlap |

**Transcript choice:** `--transcript` if given, otherwise the transcript tagged MANE Select. Without one, ExScope uses an Ensembl-canonical or RefSeq Select tag, then the longest CDS, and prints a warning. Transcripts on the primary chromosomes take precedence over copies on alt contigs.

**What you get:**
- The transcript's own exon numbers in the figure and table. Untranslated exons are skipped with `--region cds`, so BRCA1 starts at exon 2.
- `hgvs_region` for each exon (e.g. `c.671-20_4096+20`) and `low_intervals_hgvs` listing the bases below threshold in c. notation, for example `c.-19-1_-14`. Non-coding transcripts use n.
- With a capture BED as the annotation, `pct_targeted` shows how much of each exon the kit targets. Exons the kit doesn't target are listed separately ("not in capture design"), so a design gap isn't mistaken for a sequencing failure.

HGVS positions are checked against published exon boundaries: BRCA1 NM_007294.4 exon 10 = c.671_4096 and BRCA2 NM_000059.4 exon 11 = c.1910_6841. Reading a whole-genome GTF takes a few seconds; only the requested genes are kept in memory. GFF3 isn't supported for this; convert it with `gffread -T`.

## Low-memory use

mosdepth is fast, but it reserves memory for the whole longest chromosome: about 1–2 GB for a human genome, however small the data. ExScope has two depth engines:

| `--depth-engine` | Peak RAM | Notes |
|---|---|---|
| `mosdepth` | ~1–2 GB | Fastest on large exomes with several threads |
| `bedcov` | a few MB | Streams through `samtools bedcov`; same output format |
| `auto` (default) | – | `mosdepth`, unless less than 4 GB RAM is free or mosdepth is missing |

On real panel data the two agree at r = 0.99997, with 99% of targets within 2%. bedcov counts overlapping read mates twice.

The exon view reads only the requested genes' exons from the BAM, so `single` and `batch` stay small unless you also ask for PoN ratios. On a machine with 4 GB of RAM:

```bash
exscope batch sample.bam targets.bed --genes-file genes.txt -d out/ \
  --depth-engine bedcov --plot-workers 1
```

## Output files

| Command | Files |
|---|---|
| `single` | `<output>` (image or HTML), `<output>.exons.tsv`; intermediate `*_coverage.regions.bed.gz` with `--view tracks` |
| `batch` | `<gene>_exons.<fmt>`, `exon_coverage.tsv`, `batch_summary.txt` (tracks view: `<gene>_visualization.png`) |
| `segment` | `<output>.html`, `<output>_segments.tsv` |
| `reference` | `<output>.cnn` (TSV) |
| any HTML | `plotly.min.js`, written once per folder. Keep it next to the HTML files; pages then work offline |

**Per-exon table columns:**
- Always: gene, sample, exon (or target) number, chrom, start, end (0-based, half-open), length, mean/median/min depth, `pct_ge_<N>x`, bases below threshold, `low_intervals` (1-based, inclusive), status.
- Log2 ratio, when a PoN is given.
- In transcript mode: `transcript`, `hgvs_region`, `low_intervals_hgvs`, and `pct_targeted` (with a capture BED).

## Performance

Peak memory of the whole process tree, measured on an Ion Torrent BRCA panel BAM with a 284k-target exome BED:

| Command | 1.3.0 | 1.4.0 |
|---|---|---|
| `batch`, 4 genes, `--threads 4` | 8.3 GB | 0.68 GB (0.21 GB with `--plot-workers 1`) |
| `single` | 2.2 GB, 30 s | 0.19 GB, 6 s |
| depth over the whole BED | 2.1 GB (mosdepth) | 7.5 MB (`--depth-engine bedcov`) |

## Python API

```python
from exscope import load_gene_coverage, AnnotationProcessor
from exscope.visualizers import exon_view

ann = AnnotationProcessor("targets.bed")
gene = load_gene_coverage("sample.bam", ann.get_gene_regions("BRCA2"), "BRCA2", min_depth=20)
print(gene.summary())
gene.to_frame().to_csv("brca2.exons.tsv", sep="\t", index=False)
exon_view.render(gene, "brca2.html")
```

## Project structure

```
exscope/
├── cli.py                      # Command-line interface
├── core/
│   ├── annotations.py          # BED/GTF/GFF parsing and gene lookup
│   ├── bam_processor.py        # samtools wrappers
│   ├── batch_processor.py      # Multi-gene processing
│   ├── chromosome_coverage.py  # Chromosome-level ratios, karyotype
│   ├── cnv.py                  # Pool of Normals, log2 ratios, segmentation (experimental)
│   ├── contigs.py              # Matching 'chrX' and 'X' style names
│   ├── coverage.py             # Depth engines (mosdepth / samtools bedcov), build checks
│   ├── exon_coverage.py        # Per-exon, per-base depth model
│   └── transcripts.py          # GTF transcripts, MANE selection, HGVS positions
├── visualizers/
│   ├── chromosome_plot.py      # Plotly chromosome / CNV profile figures
│   ├── exon_view.py            # Exon view (matplotlib + Plotly)
│   └── genomics_track.py       # pyGenomeTracks integration
docs/                           # README figure and the script that generates it
tests/                          # pytest suite with synthetic BAM fixtures
```

## Development

```bash
pip install -e ".[dev]"
pytest
```

The tests build small synthetic BAM and BED files (`tests/conftest.py`), so they need no external data. Tests that call samtools or mosdepth are skipped when those tools are missing.

## Tools used

- **mosdepth**: Pedersen BS, Quinlan AR. (2018) *mosdepth: quick coverage calculation for genomes and exomes*. Bioinformatics 34(5):867–868. [doi:10.1093/bioinformatics/btx699](https://doi.org/10.1093/bioinformatics/btx699)
- **samtools**: Li H, et al. (2009) *The Sequence Alignment/Map format and SAMtools*. Bioinformatics 25(16):2078–2079. [doi:10.1093/bioinformatics/btp352](https://doi.org/10.1093/bioinformatics/btp352)
- **pyGenomeTracks**: Lopez-Delisle L, et al. (2021) *pyGenomeTracks: reproducible plots for multivariate genomic datasets*. Bioinformatics 37(3):422–423. [doi:10.1093/bioinformatics/btaa692](https://doi.org/10.1093/bioinformatics/btaa692)
- **bedtools**: Quinlan AR, Hall IM. (2010) *BEDTools: a flexible suite of utilities for comparing genomic features*. Bioinformatics 26(6):841–842. [doi:10.1093/bioinformatics/btq033](https://doi.org/10.1093/bioinformatics/btq033)
- **pysam**: [github.com/pysam-developers/pysam](https://github.com/pysam-developers/pysam)

## Citation

If you use ExScope in your research, please cite the tools above and:

```
Khan T. ExScope: exon-level coverage visualisation for exome and panel sequencing.
GitHub: https://github.com/Taimoor-Khan-bt/exscope
```

## License

MIT. See [LICENSE](LICENSE).

## Contact

- **Author**: Taimoor Khan
- **Email**: taimoorkhan@scichores.com
- **GitHub**: [github.com/Taimoor-Khan-bt/exscope](https://github.com/Taimoor-Khan-bt/exscope)

Release history: see [CHANGELOG.md](CHANGELOG.md).
