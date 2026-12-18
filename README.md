# CNVPipe - an integrated and robust CNV calling pipeline

CNVPipe integrates several popular CNV calling methods and designed various score metrics to filter false positive callings, aims at reaching higher sensitivity and lower false discovery rate. CNVPipe uses Snakemake as backend to make it highly robust and reproducible between different machines.

## CNVPipe workflow

CNVPipe accept fastq files as input, then perform reads filtering by [fastp](https://github.com/OpenGene/fastp) and reads alignment by [bwa mem](http://bio-bwa.sourceforge.net/bwa.shtml). It will automatically determine an optimal CNV calling resolution if users not provide one. Then CNVPipe parallelly call CNVs by using five methods, including [CNVKit](https://github.com/etal/cnvkit), [CNVpytor](https://github.com/abyzovlab/CNVpytor), [cn.MOPS](http://bioconductor.org/packages/devel/bioc/html/cn.mops.html), [Smoove](https://github.com/brentp/smoove) and [Delly](https://github.com/dellytools/delly). After that, CNVPipe will adopt different strategies to recursively merge the CNV set from different methods based on the read depth. To obtain high-confidence CNVs, CNVPipe firstly use [duphold](https://github.com/brentp/duphold) to calculate the adjacent read depth of CNVs and assign "duphold score" for each CNV entry. Secondly, CNVPipe use [CNVFilteR](http://bioconductor.org/packages/release/bioc/html/CNVfilteR.html) to filter likely false positive CNVs based on B allele frequency of SNPs. In addition, CNVPipe calculate the overlap length between identified CNVs and genomic low-complexity regions to further refine the CNV set. To predict the pathogenicity of CNVs, CNVPipe compare the identified CNVs with CNVs frequently (>1%) appeared in healthy population, and assign a score based on the overlap fraction. CNVPipe also utilize [ClassifyCNV](https://github.com/Genotek/ClassifyCNV) to do a pathogenicity prediction. Finally CNVPipe will give a CNV list with various score metrics, predicted pathogenicity and possibly affected dosage-sensitive genes, and also give a list of figures showing read depth and BAF of high-confidence CNVs.

The following figure demonstrates the workflow of CNVPipe.

![CNVPipe workflow](/doc/logo/CNVPipe-workflow.png)

## Requirements

- Snakemake >= 5.7 (tested with 9.x; see compatibility note below)
- conda or mamba
- Reference genome (FASTA, indexed with BWA, samtools, and GATK)
- Resource files (see [Download resources](#download-cnvpipe-and-resource-files))

### Snakemake 9.x compatibility note

Snakemake 9.x deprecates `--conda-frontend mamba`. If using Snakemake >= 9, omit the `--conda-frontend mamba` flag. The default profile at `profiles/default/` is pre-configured for this. If you experience scheduling stalls, restarting Snakemake resolves the issue.

## Set up and usage

### Install Snakemake

You can follow the [Snakemake](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html) to install it through [conda](https://conda.pydata.org/) or [mamba](https://github.com/mamba-org/mamba).

Following is how I install Snakemake and use it in an isolated environment.

    wget https://github.com/conda-forge/miniforge/releases/latest/download/Mambaforge-Linux-x86_64.sh
    bash Mambaforge-Linux-x86_64.sh
    mamba create -c conda-forge -c bioconda -n snakemake snakemake
    mamba activate snakemake

### Download CNVPipe and resource files

Clone CNVPipe into your local directory

    git clone https://github.com/sunjh22/CNVPipe.git

There is a directory `resources` under CNVPipe, we recommend store all resouce files in it. Some resource files have been uploaded into GitHub, but some of them are very large, thus need to be downloaded from original source. Make separate directory for these files.

    mkdir -p resources/{refs,Delly,GATK}

Then download from following resources.
1. Download human reference genome from [UCSC](http://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/) into `resources/refs/` if no reference genome;
2. Download Delly mappbility file from [Delly](https://gear-genomics.embl.de/data/delly/) into `resources/Delly/`, remember to download all three `GRCh38` files;
3. Download GATK bundle files from [here](https://console.cloud.google.com/storage/browser/genomics-public-data/resources/broad/hg38/v0/) into `resources/GATK`, all vcf files and their index are required.

### About calling resolution

A good resolution is critical for whole-genome level CNV calling, users could specifiy a value in `config` file. Based on the simulation study, we have some recommendations for different depth of data.
| Depth of data | Optimal resolution |
|:-------------:|:------------------:|
| 0.1x          | 369300             |
| 0.5x          | 73800              |
| 1x            | 36800              |
| 5x            | 7400               |
| 10x           | 3600               |
| 30x           | 1200               |

Alternatively, CNVPipe could estimate a resolution based on the median depth of input samples by ensuring each bin has 37500 base covered. To do this, we need to first run with

    snakemake --use-conda --cores 10 --directory /your/working/directory autobinBydepth

This will produce a `logs/autobin/binsize.txt` file, which will be read in real CNV calling process. Actually this step will do reads filtering and alignment, thus in later CNV calling, these pre-processing steps will be skipped.

### Run CNVPipe

Notice that this workflow should always be ran under `CNVPipe` directory, users could change the working directory for different dataset. Under working directory, there should exist a folder containing fastq files of all samples, a sample sheet cantaining the location of samples' fastq files and a config file. 

1. The sample sheet could be generated by a script in `scripts/generateTable.py`, the output is `samples.tsv`. Note that [cn.MOPS](http://bioconductor.org/packages/devel/bioc/html/cn.mops.html) requires at least 6 samples to run as it applied a mixed Poission model, and [CNVKit](https://github.com/etal/cnvkit) generally requires at least one control sample. To let CNVPipe better differentiate experiment and control samples, the sample name of a control sample has to start with 'control-'. The script below takes care of that automatically for fastq files whose name starts with `control` (for example, `control1_1.fq.gz` becomes sample `control-1`), while other files keep their name. If your control files are named differently, for example `myControl_1.fq.gz`, rename them to `control-myControl_1.fq.gz` beforehand. Then run the following script to generate the sample sheet.

        cd /your/working/directory
        python generateTable.py /working/directory/of/fastq/files

2. The config file could be copied from `CNVPipe` directory into working directory, users need to modify the path of various resource files in it, and specify a resolution if you do not want CNVPipe to calculate one.

3. Make sure `snakemake` environment is activated, then run CNVPipe using the default profile for convenience:

        snakemake --profile profiles/default --directory /your/working/directory

   Or without a profile:

        snakemake --use-conda --cores 10 --directory /your/working/directory

You can use Snakemake `dry run` to do a test first

    snakemake --profile profiles/default --directory /your/working/directory -n

You can also run specific rules separately, for example, if you are interested in Delly, you can run with

    snakemake --use-conda --cores 10 --directory /your/working/directory all_delly

Other options include:
- all_prep: only build reference genome indices
- all_fastp: only do reads filtering
- all_bwamem: only do bwa mapping and base recalibration
- all_gatk: only do GATK SNP calling
- all_freebayes: only do Freebayes SNP calling
- all_cnvkit: only run CNVKit
- all_cnvpytor: only run CNVpytor
- all_mops: only run cn.MOPS
- all_smoove: only run Smoove
- all_merge_CNVCall: only merge calls across tools
- all_duphold: only run duphold scoring

Snakemake also provides an option to generate a graph showing all connected rules by

    snakemake --directory /your/working/directory --rulegraph | dot -Tpdf > dag.pdf

### Configuration

The config file (`config.yaml`) is validated against a JSON schema at startup. Key parameters:

| Parameter | Description |
|-----------|-------------|
| `data.samples` | Path to samples TSV |
| `data.genome` | Reference genome FASTA |
| `data.phenotype` | Optional sample phenotype/metadata TSV for cohort report stratification |
| `params.species` | `human`, `rice`, or `others` |
| `params.genome-build` | `hg38` or `hg19` (for ClassifyCNV; human only) |
| `params.binSize` | CNV calling resolution (see table above) |
| `params.single-cell` | Enable single-cell mode |
| `params.gatk.java-heap` | GATK Java heap in GB (default: 4) |
| `params.gatk.java-heap-hc` | HaplotypeCaller Java heap in GB (default: 20) |
| `params.report.*` | Report options: `top-n-plots`, `top-n-recurrent`, `plot-format`, `dpi`, `include-baf`, `include-samplot` (default `False`), `threads`, `sc-min-reads`, `sc-min-median-count`, `sc-profile-cells`, `sc-clusters` |

All dependencies are managed through conda environments (see `envs/`). No runtime package installation occurs.

### Output of CNVPipe

The output of CNVPipe includes an interactive self-contained HTML report, publication-ready summary & regional figures, reads quality summary, and refined CNV tables for each sample.

- **Bulk WGS Interactive HTML Report**: `res/report/CNVPipe_report.html` — self-contained offline dashboard featuring an Executive Cohort Overview (with optional phenotype stratification), Read QC & Filtering Funnel, Ensemble Caller Concordance, Genome-Wide CNV Landscape & Per-Sample Karyograms, an interactive searchable/filterable/exportable CNV Explorer, 3-track Regional CNV Evidence plots (Normalized Read Depth + SNP BAF + RefSeq/ClinGen genes), and Recurrent CNV summaries.
- **Single-Cell DNA-seq Interactive HTML Report**: `res/report/CNVPipe_sc_report.html` — self-contained offline dashboard featuring Cell QC & MAPD noise diagnostics, Ploidy & SSE fit distributions, a genome-wide clustered Integer Copy-Number Heatmap (PNG + vector PDF), Subclone Consensus Profiles & altered segments table, Diploid-Rooted Clonal Phylogeny (Neighbor-Joining/UPGMA + Newick `.nwk` + 2D PCA), CNV Instability/Breakpoint scores, and Representative Single-Cell Genomic Profiles.
- **Static Figures & Summary Tables**: `res/report/figures/` (PNG, plus PDF if `params.report.plot-format: "pdf"`) and `res/report/tables/` (`cohort_summary.tsv`, `all_cnvs_annotated.tsv`, `filtering_funnel.tsv`, `report_metrics.json` for bulk; `sc_cell_summary.tsv`, `sc_clone_summary.tsv`, `sc_segments_summary.tsv`, `sc_clonal_tree.nwk`, `sc_metrics.json` for single-cell).
- **Optional Samplot SV Views**: `res/report/samplot/{sample}/` (generated when `params.report.include-samplot: True`).
- **MultiQC Read Summary**: `cleaned/multiqc-report.html` (FASTQ input mode).
- **Per-Tool & Final CNV Tables**: Under `res/` (`CNVPipe`, `CNVKit`, `CNVpytor`, `cn.MOPS`, `Delly`, `Smoove`). For human runs, `res/CNVPipe/{sample}.bed` contains full scores (`AS, DS, GS, MS, NS, PS`), `CNVfilteR` verdict, pathogenicity classification, and dosage-sensitive genes, alongside the priority-ranked `res/CNVPipe/{sample}.priority.bed`.

## Run on clusters

To run CNVPipe on cluster environment, we need to set up some "profiles" to correctly get the resources required in our pipeline. Snakemake provided some profile templates for different cluster environments at [here](https://github.com/Snakemake-Profiles).

### Default profile

A default profile is provided at `profiles/default/config.yaml`. Edit `conda-prefix` there once to avoid passing it on every invocation. The profile enables `--use-conda` and sets reasonable defaults.

### Run on pbs-torque

A template profile for pbs-torque environment is provided under `profiles/pbs-torque/`. You might need to adjust the parameters such as cores and jobs in profile to fit into your cluster configuration. To run CNVPipe on pbs-torque cluster

    snakemake --use-conda --profile profiles/pbs-torque --directory /your/working/directory 

## Security

- All external tool invocations use list-form arguments (no shell injection vectors).
- No runtime package installation: all Python and R dependencies are declared in conda environment YAML files with exact version pinning.
- Config validation runs at startup to catch misconfigurations early.
- No hardcoded filesystem paths in VCF headers or R scripts.
