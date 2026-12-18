# CNVPipe — Ensemble Bulk WGS & Single-Cell DNA-seq CNV Pipeline

**CNVPipe** is a reproducible Snakemake workflow for copy-number variation (CNV) calling, filtering, prioritization, and interactive visualization across both **bulk whole-genome sequencing (WGS)** and **single-cell DNA sequencing (scDNA-seq)**.

- **Bulk WGS mode**: Combines five complementary CNV callers ([CNVKit](https://github.com/etal/cnvkit), [CNVpytor](https://github.com/abyzovlab/CNVpytor), [cn.MOPS](https://bioconductor.org/packages/release/bioc/html/cn.mops.html), [Smoove](https://github.com/brentp/smoove), and [Delly](https://github.com/dellytools/delly)) with depth-aware merging, [duphold](https://github.com/brentp/duphold) flank-depth scoring, [CNVfilteR](https://bioconductor.org/packages/release/bioc/html/CNVfilteR.html) SNP B-allele frequency (BAF) validation, low-mappability and population-frequency scoring, and [ClassifyCNV](https://github.com/Genotek/ClassifyCNV) ACMG pathogenicity annotation.
- **Single-Cell DNA-seq mode**: Performs variable-bin read counting, GC-LOWESS normalization, Circular Binary Segmentation (CBS), least-squares ploidy estimation, multi-cell QC integration (`cnaMatrix.txt`), unsupervised subclone detection, diploid-rooted clonal phylogeny reconstruction, and per-cell genomic profiling.
- **Offline Interactive HTML Reports**: Generates self-contained, publication-ready dashboards (`CNVPipe_report.html` for bulk WGS and `CNVPipe_sc_report.html` for single-cell) with zero external CDN dependencies, plus high-DPI PNG/PDF figures and structured TSV/JSON/Newick outputs.

## Workflow Overview

![CNVPipe workflow](/doc/logo/CNVPipe-workflow.png)

### Bulk WGS Pipeline
1. **Preprocessing** *(skipped when `params.bam-input: True`)*: Read QC & trimming with [fastp](https://github.com/OpenGene/fastp) + [MultiQC](https://multiqc.info/), alignment with [BWA-MEM](https://github.com/lh3/bwa), duplicate marking, and optional GATK BQSR.
2. **Adaptive Resolution**: Uses a user-configured `params.binSize` or automatically estimates an optimal bin size via `autobinBydepth`.
3. **Ensemble CNV & SNP Calling**: Runs 3 read-depth callers (`CNVKit`, `CNVpytor`, `cn.MOPS`) and 2 read-pair/split-read callers (`Smoove`, `Delly`) in parallel, alongside `FreeBayes` (default) or `GATK HaplotypeCaller` SNP calling (human mode).
4. **Merging, Filtering & Prioritization**: Recursively merges overlapping calls across callers, evaluates flank read depth (`duphold`), BAF support (`CNVfilteR`), low-mappability overlap, common normal CNV overlap (`dbVar`), and ACMG pathogenicity (`ClassifyCNV`), outputting full-metric and priority-ranked BED tables plus optional cohort recurrent CNVs (`settings.recurrent: True`).
5. **Visualization & Reporting**: Produces `res/report/CNVPipe_report.html`, cohort figures, per-sample karyograms, and native 3-track regional evidence plots (Normalized Read Depth + SNP BAF + RefSeq/ClinGen genes), with optional `samplot` SV read-pair plots.

### Single-Cell DNA-seq Pipeline (`params.single-cell: True`)
1. **Preprocessing & Bin Counting**: Aligns single-cell FASTQs (or reads pre-aligned BAMs) and counts mapped reads across genomic variable bins (`counts/{sample}.varbin.txt`, `counts/{sample}.stats.txt`).
2. **GC Normalization, CBS & Ploidy Estimation**: Performs LOWESS GC correction, DNAcopy CBS segmentation, and least-squares integer copy-number ploidy selection (`segment/{sample}.cna.txt`, `segment/{sample}.ploidy.txt`).
3. **Matrix Integration & Subclone Reporting**: Filters low-depth cells (`sc-min-reads`, `sc-min-median-count`) into `cnaMatrix.txt`, clusters passing cells into subclones, reconstructs a diploid-rooted clonal phylogeny, and builds `res/report/CNVPipe_sc_report.html`.

---

## Requirements

- **Snakemake** >= 5.7 (tested with Snakemake 7.x and 9.x; see compatibility note below)
- **conda** or **mamba** (all per-rule dependencies are declared in `envs/*.yaml`; no runtime package installation)
- **Reference genome FASTA** (missing `.fai`, `.dict`, and `.bam.bai` indices are built automatically)
- **Resource files** (see [Download CNVPipe and resource files](#download-cnvpipe-and-resource-files))

### Snakemake 9.x Compatibility Note
Snakemake 9.x deprecates `--conda-frontend mamba`. If using Snakemake >= 9, omit `--conda-frontend mamba`. The default profile at `profiles/default/config.yaml` is pre-configured accordingly.

---

## Installation & Setup

### 1. Install Snakemake

```bash
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh
mamba create -c conda-forge -c bioconda -n snakemake snakemake
mamba activate snakemake
```

### 2. Download CNVPipe and Resource Files

```bash
git clone https://github.com/sunjh22/CNVPipe.git
cd CNVPipe
mkdir -p resources/{refs,Delly,GATK}
```

Bundled human/rice exclusion lists, `dbVar` normal CNVs, and `ClassifyCNV` annotations are included under `resources/`. Large reference files should be downloaded separately:
1. **Reference genome** (e.g., GRCh38 analysisSet) from [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/) into `resources/refs/`.
2. **Delly mappability file** (human bulk only) from [Delly](https://gear-genomics.embl.de/data/delly/) into `resources/Delly/` (all three `GRCh38` files).
3. **GATK bundle files** (only required if `settings.bqsr: True` or `settings.gatk-snp: True`) from the [GATK Resource Bundle](https://console.cloud.google.com/storage/browser/genomics-public-data/resources/broad/hg38/v0/) into `resources/GATK/` (VCFs + `.tbi` indices).
4. **Single-cell bin files** (single-cell mode only): `data.bin-boundary` (GC content & bin coordinates) and optional `data.bad-bins` mask.

---

## Choosing a Calling Resolution (Bulk WGS)

Recommended `params.binSize` values by sequencing depth:

| Sequencing Depth | Recommended `binSize` (bp) |
|:----------------:|:--------------------------:|
| 0.1x             | 369300                     |
| 0.5x             | 73800                      |
| 1x               | 36800                      |
| 5x               | 7400                       |
| 10x              | 3600                       |
| 30x              | 1200                       |

Alternatively, CNVPipe can automatically estimate a resolution ensuring ~37,500 covered bases per bin across the median sample depth:

```bash
snakemake --use-conda --cores 10 --directory /your/working/directory autobinBydepth
```

This writes `logs/autobin/binsize.txt`, which is automatically picked up by subsequent CNV calling runs.

---

## Usage

Always run Snakemake from the `CNVPipe` repository root while pointing `--directory` to your project working directory containing `samples.tsv`, `config.yaml`, and input FASTQs (or `mapped/*.bam` when `params.bam-input: True`).

### 1. Generate `samples.tsv`

Use `scripts/generateTable.py` to build `samples.tsv` from a FASTQ directory. Note that `cn.MOPS` requires at least 6 samples and `CNVKit` works best with at least one control sample. Control samples must be prefixed with `control-` (`generateTable.py` automatically normalizes filenames beginning with `control`, e.g., `control1_1.fq.gz` → `control-1`):

```bash
cd /your/working/directory
python /path/to/CNVPipe/scripts/generateTable.py /path/to/fastq_dir
```

In BAM input mode (`params.bam-input: True`), `samples.tsv` only requires a single `sample` column matching `mapped/{sample}.bam`.

### 2. Configure `config.yaml`

Copy `config.yaml` into `/your/working/directory` and update paths and parameters. All configuration fields are validated against `schemas/config.schema.yaml` at startup.

- **Optional phenotype / cell metadata**: Set `data.phenotype` to a TSV with sample/cell IDs and metadata columns (e.g., `PatientID`, `Gender`, `Phenotype` for bulk WGS, or a 2-column cell-group trait file for single-cell) to enable cohort/subclone stratification in the HTML report.
- **Single-cell mode**: Set `params.single-cell: True`, provide `data.bin-boundary` (and optional `data.bad-bins`), and set `params.ploidy` (`"2"`, `"1.7/2/3/3.3"`, or `"auto"` to sweep `1.5–5.5`).
- **Non-human bulk WGS**: Set `params.species: "rice"` or `"others"`; human-only pathogenicity/BAF modules are skipped automatically.

### 3. Dry-Run & Execute

```bash
# Validate DAG first (dry run)
snakemake --profile profiles/default --directory /your/working/directory -n

# Run with the default profile
snakemake --profile profiles/default --directory /your/working/directory

# Or run explicitly without a profile
snakemake --use-conda --cores 10 --directory /your/working/directory
```

### Targeted Rules

You can invoke individual stages directly:

- `all_prep` — Build reference genome indices
- `all_fastp` — Read trimming & MultiQC report
- `all_bwamem` — BWA-MEM alignment (and optional BQSR)
- `autobinBydepth` — Estimate optimal `binSize` from mapped depth
- `all_cnvkit`, `all_cnvpytor`, `all_mops`, `all_smoove`, `all_delly` — Run an individual CNV caller
- `all_freebayes`, `all_gatk` — Run SNP calling
- `all_merge_CNVCall`, `all_duphold` — Merge calls or compute duphold scores
- `build_bulk_report` / `build_sc_report` — Rebuild only the bulk or single-cell HTML report

Export a DAG diagram with:

```bash
snakemake --directory /your/working/directory --rulegraph | dot -Tpdf > dag.pdf
```

### Standalone Report Generation (Existing Runs)

You can also regenerate bulk or single-cell reports directly on an already-completed analysis directory without re-running callers (using the `envs/report_builder.yaml` environment):

```bash
# Bulk WGS report
python scripts/collectReportMetrics.py \
  --workdir /path/to/analysis --samples S1 S2 --controls control-1 \
  --fai /path/to/hg38.fa.fai --phenotype /path/to/phenotype.tsv \
  --out-dir /path/to/analysis/res/report/tables
python scripts/plotBulkFigures.py \
  --workdir /path/to/analysis \
  --metrics /path/to/analysis/res/report/tables/report_metrics.json \
  --all-cnvs /path/to/analysis/res/report/tables/all_cnvs_annotated.tsv \
  --out-dir /path/to/analysis/res/report/figures \
  --top-n-plots 10 --dpi 200 --threads 8
python scripts/buildBulkReport.py \
  --metrics /path/to/analysis/res/report/tables/report_metrics.json \
  --all-cnvs /path/to/analysis/res/report/tables/all_cnvs_annotated.tsv \
  --manifest /path/to/analysis/res/report/figures/figures_manifest.json \
  --template report/templates/bulk_report.html \
  --output /path/to/analysis/res/report/CNVPipe_report.html

# Single-cell DNA-seq report
python scripts/plotSingleCell.py \
  --cna-matrix /path/to/sc_analysis/cnaMatrix.txt \
  --workdir /path/to/sc_analysis \
  --out-tables-dir /path/to/sc_analysis/res/report/tables \
  --out-figures-dir /path/to/sc_analysis/res/report/figures \
  --profile-cells 12 --dpi 200 --threads 8
python scripts/buildScReport.py \
  --metrics /path/to/sc_analysis/res/report/tables/sc_metrics.json \
  --cell-summary /path/to/sc_analysis/res/report/tables/sc_cell_summary.tsv \
  --clone-summary /path/to/sc_analysis/res/report/tables/sc_clone_summary.tsv \
  --segments-summary /path/to/sc_analysis/res/report/tables/sc_segments_summary.tsv \
  --manifest /path/to/sc_analysis/res/report/figures/sc_figures_manifest.json \
  --template report/templates/sc_report.html \
  --output /path/to/sc_analysis/res/report/CNVPipe_sc_report.html
```

---

## Configuration Reference

| Parameter | Default | Description |
|-----------|---------|-------------|
| `data.samples` | *(required)* | Path to `samples.tsv` |
| `data.genome` | *(required)* | Path to reference genome FASTA |
| `data.phenotype` | `""` | Optional sample/cell phenotype or metadata TSV for report stratification |
| `data.bin-boundary` | — | Genomic bin boundaries & GC content file (required when `single-cell: True`) |
| `data.bad-bins` | `""` | Optional bad-bin exclusion mask for single-cell segmentation |
| `settings.bqsr` | `False` | Enable GATK Base Quality Score Recalibration |
| `settings.gatk-snp` | `False` | Use GATK HaplotypeCaller instead of FreeBayes (for `binSize < 4000`) |
| `settings.recurrent` | `False` | Compute cohort recurrent CNVs (human bulk) |
| `params.bam-input` | `False` | Start directly from pre-aligned `mapped/{sample}.bam` files |
| `params.species` | `"human"` | Species mode: `human`, `rice`, or `others` |
| `params.genome-build` | `"hg38"` | Human genome build for ClassifyCNV (`hg38` or `hg19`) |
| `params.single-cell` | `False` | Switch workflow to single-cell DNA-seq mode |
| `params.ploidy` | `"2"` | Single-cell ploidy spec: fixed (`"2"`), candidate list (`"1.7/2/3/3.3"`), or `"auto"` |
| `params.binSize` | `1200` | Bulk WGS calling resolution in bp |
| `params.recurrent-threshold` | `5` | Minimum sample count for recurrent CNV detection |
| `params.gatk.java-heap` / `java-heap-hc` | `"4"` / `"20"` | GATK JVM heap memory in GB |
| `params.report.top-n-plots` | `10` | Top prioritized CNVs plotted per bulk sample |
| `params.report.top-n-recurrent` | `15` | Top recurrent CNVs plotted in multi-sample overlays |
| `params.report.plot-format` | `"png"` | Static figure export format (`"png"` or `"pdf"`) |
| `params.report.dpi` | `200` | Resolution (DPI) for rendered figures |
| `params.report.include-baf` | `True` | Include SNP BAF track in bulk regional plots (human) |
| `params.report.include-samplot` | `False` | Optional auxiliary `samplot` SV read-pair plots |
| `params.report.threads` | `4` | Parallel worker processes for figure rendering |
| `params.report.sc-min-reads` | `700000` | Single-cell QC cutoff: minimum total mapped bin reads |
| `params.report.sc-min-median-count` | `35` | Single-cell QC cutoff: minimum median reads per bin |
| `params.report.sc-profile-cells` | `12` | Number of representative single-cell profiles to render |
| `params.report.sc-clusters` | `0` | Subclone cluster count (`0` = auto-select `2..8` by silhouette, or fixed int) |

---

## Outputs

### Bulk WGS
- **Interactive HTML Report**: `res/report/CNVPipe_report.html` — 6-tab offline dashboard:
  1. **Cohort Overview**: KPI cards, phenotype burden breakdown, searchable per-sample table.
  2. **QC & Ensemble Concordance**: Read QC (`fastp`), monotonic filtering funnel (`Merged → duphold → CNVfilteR → Final`), UpSet multi-caller intersections, size-stratified caller share, and size/CN/ACMG distributions.
  3. **Genome-Wide Landscape**: Cohort CNV carrier frequency map (scaled from `.fai`) and per-sample karyograms.
  4. **Prioritized CNV Explorer**: Client-side filterable, sortable, gene-searchable table with one-click TSV export and jump-to-evidence links.
  5. **Regional Evidence Gallery**: Native 3-track Depth + FreeBayes/GATK BAF + RefSeq/ClinGen Gene plots (paginated & lazy-loaded for `100+` sample cohorts, with optional `samplot` toggle).
  6. **Recurrent CNVs & Phenotype**: Recurrent carrier heatmap and multi-sample regional overlays (when `settings.recurrent: True`).
  - *(For cohorts with >80 total figures, the HTML links relatively to `res/report/figures/` for fast loading; keep `CNVPipe_report.html` alongside `figures/` when copying.)*
- **Summary Tables**: `res/report/tables/` (`cohort_summary.tsv`, `all_cnvs_annotated.tsv`, `filtering_funnel.tsv`, `report_metrics.json`).
- **Per-Tool & Final CNV BEDs**: `res/CNVPipe/{sample}.bed` and `res/CNVPipe/{sample}.priority.bed` (human) or `res/CNVpipe/{sample}.bed` (non-human), plus per-caller calls under `res/{CNVKit,CNVpytor,cn.MOPS,Delly,Smoove}/`.
- **Optional Samplot Views**: `res/report/samplot/{sample}/` (when `params.report.include-samplot: True`).
- **MultiQC Summary**: `cleaned/multiqc-report.html` (FASTQ input mode).

### Single-Cell DNA-seq
- **Interactive HTML Report**: `res/report/CNVPipe_sc_report.html` — 5-tab offline dashboard:
  1. **Cohort Overview**: KPI cards, subclone architecture table, and searchable/sortable/exportable per-cell metrics table.
  2. **Cell QC & Ploidy**: Sequencing depth QC scatter, bin-to-bin noise (`MAPD`), ploidy histogram, least-squares SSE fit diagnostics, and optional `fastp` read QC.
  3. **CN Heatmap & Clones**: Ward-clustered genome-wide integer CN heatmap (`sc_heatmap.png` & vector `sc_heatmap.pdf`) with Clone/Ploidy/Metadata sidebars and FGA bars, cohort alteration frequency + subclone consensus profiles, and a filterable/exportable consensus altered segments table.
  4. **Phylogeny & Instability**: Diploid-rooted Neighbor-Joining (or UPGMA for >250 cells) clonal phylogeny (`sc_tree.png` & vector `sc_tree.pdf`) + 2D PCA subclone map, ranked per-cell FGA waterfall, and subclone breakpoint distributions.
  5. **Single-Cell Profiles**: Filterable gallery of 2-track genome-wide profiles (`lowratio × ploidy` scatter + CBS segment overlay + aligned integer CN strip) stratified across detected subclones.
- **Data Matrix, Tables & Tree**: `cnaMatrix.txt`, `counts/{sample}.varbin.txt`, `segment/{sample}.cna.txt`, and `res/report/tables/` (`sc_cell_summary.tsv`, `sc_clone_summary.tsv`, `sc_segments_summary.tsv`, `sc_clonal_tree.nwk`, `sc_metrics.json`).

---

## Running on HPC Clusters

### Default Profile
`profiles/default/config.yaml` enables `--use-conda` and sensible defaults. Edit `conda-prefix` once in that file to share Conda environments across projects.

### PBS / Torque Profile
A template cluster profile is provided under `profiles/pbs-torque/`. Adjust queue/resource defaults as needed, then run:

```bash
snakemake --use-conda --profile profiles/pbs-torque --directory /your/working/directory
```

---

## Software Versions, Trained Models & Reproducibility

CNVPipe **v1.0.0** (tracked in `VERSION`) records exact software, environment, and model provenance for every run in `res/report/tables/software_versions.json` and inside the collapsible **Software Versions, Trained Model & Environment Provenance** panel of both HTML reports.

### Pinned Software & Conda Environments (`envs/*.yaml`)

| Stage / Module | Conda Environment | Key Pinned Software Versions |
|----------------|-------------------|------------------------------|
| Read QC & Trimming | `envs/fastp.yaml`, `envs/multiqc.yaml` | `fastp 0.23.2`, `MultiQC 1.14` |
| Alignment & Preprocessing | `envs/pre-processing.yaml` | `bwa 0.7.17`, `GATK4 4.1.4.1`, `samtools 1.12`, `Python 3.7.10`, `pandas 1.3.1`, `numpy 1.21.2` |
| CNVKit | `envs/cnvkit.yaml` | `CNVKit 0.9.10`, `numpy 1.26.4` |
| CNVpytor | `envs/cnvpytor.yaml` | `CNVpytor 1.2.1`, `Python 3.8` |
| cn.MOPS & CNVfilteR | `envs/cnmops.yaml` | `R 4.3.2`, `cn.mops 1.48.0`, `CNVfilteR 1.16.0`, `BSgenome.Hsapiens.UCSC.hg38 1.4.5`, `dplyr 1.1.4`, `magrittr 2.0.3` |
| Smoove & Duphold | `envs/smoove.yaml` | `smoove 0.2.8`, `duphold 0.2.1`, `svtyper 0.7.1` |
| Delly | `envs/delly.yaml` | `Delly 1.1.5`, `bcftools 1.16` |
| FreeBayes | `envs/freebayes.yaml` | `FreeBayes 1.3.6`, `bcftools 1.16` |
| ClassifyCNV & BED Ops | `envs/classifycnv.yaml` | `Python 3.10.1`, `bedtools 2.30.0` (bundled `gnomAD v2.1.1`, `DECIPHER HI v3`, `ExAC pLI`, `ClinGen` HI/TS, `dbVar` common CNVs) |
| Single-Cell Counting & CBS | `envs/pysam.yaml` | `Python 3.10.12`, `pysam 0.20.0`, `sambamba 1.0`, `R 4.3.2`, `DNAcopy 1.76.0` |
| Visualization & HTML Reports | `envs/report_builder.yaml` | `Python 3.10.12`, `pandas 2.2.3`, `numpy 2.1.3`, `scipy 1.14.1`, `matplotlib-base 3.9.2`, `jinja2 3.1.4`, `pysam 0.22.1` |
| Auxiliary Samplot (Optional) | `envs/report.yaml` | `Python 3.6.15`, `samplot 1.3.0`, `pandas 0.20.3`, `kmeans1d 0.5.0` |
| Pre-Trained Classifiers | `envs/ml_models.yaml` | `Python 3.10.12`, `scikit-learn 1.0.2`, `joblib 1.2.0`, `numpy 1.23.5`, `pandas 1.5.3` |

### Trained Model Versioning & Checksums (`resources/MODEL_MANIFEST.json`)

The canonical pre-trained CNV classifier for release **v1.0.0** is **`CNVPipe-RBFSVM-v1.0.0`** (`sklearn.svm.SVC`, `kernel="rbf"`, `gamma="scale"`, paired with `StandardScaler` over 13 features: `size`, `cn`, `accumScore`, `depthScore`, `dhfc`, `dhbfc`, `dhffc`, `tools`, `toolNum`, `gc`, `cnvfilter`, `goodScore`, `mapScore`), serialized with `scikit-learn == 1.0.2`:

| Artifact | Path | Role | SHA-256 |
|----------|------|------|---------|
| Classifier | `resources/SVM3/RBFSVM.4.pkl` | Canonical (`CNVPipe-RBFSVM-v1.0.0`) | `0ec9dec221a61ee28f2b18bf0ec69802d492e7460bd1462bb84062913a4166bf` |
| Feature Scaler | `resources/SVM3/RBFSVM.4.scaler.joblib` | Canonical companion scaler | `cded59234bddb44a7bd5081b1db6e950743cf27c1d2b969a1ec0387642691e53` |

Full SHA-256 checksums for all 73 archived benchmark and cross-validation models under `resources/` are recorded in [`resources/MODEL_MANIFEST.json`](resources/MODEL_MANIFEST.json). Load models using `envs/ml_models.yaml` (`scikit-learn==1.0.2`) to guarantee exact numerical reproducibility.

### Security & Workflow Guarantees

- All external tool invocations use list-form arguments (no shell injection vectors).
- All Python and R dependencies are explicitly pinned in `envs/*.yaml` with no runtime package installation.
- `config.yaml` and `samples.tsv` are schema-validated at startup, with duplicate-sample and conditional resource checks.
- Per-sample outputs eliminate parallel file-append race conditions across both bulk and single-cell workflows.

---

## Citation & Archival Release

Citation and archival metadata are provided in [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) (MIT License):

- **Author**: Jiahong Sun ([ORCID: 0000-0001-9488-0528](https://orcid.org/0000-0001-9488-0528)), Department of Health Technology and Informatics, The Hong Kong Polytechnic University
- **Release**: `v1.0.0` (`https://github.com/sunjh22/CNVPipe`)
- **Zenodo Archive**: Once GitHub Release `v1.0.0` is published with Zenodo integration enabled, cite the version-specific Zenodo DOI minted for `v1.0.0` alongside the software version.
