#! /usr/bin/env snakemake

# Import config file
configfile: "config.yaml"

# Include config file, get sample and control names, print CNVPipe interface
include: "rules/common.smk"

# Reference indexing (faidx, sequence dictionary) and BAM indexing are always available,
# including in bam-input mode, so missing indices are created automatically.
include: "rules/pre-processing.smk"

# Do quality control and read alignment if input files are fastq, otherwise skip these steps
if not config['params'].get('bam-input', False):
    # Reads filtering by Fastp
    include: "rules/fastp.smk"

    # Map reads with BWA
    include: "rules/bwamem.smk"

if config['params'].get('single-cell', False):
    include: "rules/varbin.smk"
else:
    # Automatically determine bin size
    include: "rules/autobin.smk"

    # CNV calling by 3 read-depth based methods
    include: "rules/cnvkit.smk"
    include: "rules/cnvpytor.smk"
    include: "rules/cnmops.smk"

    # CNV calling by 2 read-pair and split-read based methods
    include: "rules/smoove.smk"
    include: "rules/delly.smk"

    # SNP calling by freebayes or gatk based on read depth
    # 4k binSize generally equals to 10X read depth
    include: "rules/gatk.smk"
    include: "rules/freebayes.smk"

    # Merge CNVs from different tools and assign quality score based on various metrics
    include: "rules/merge.smk"

    # Plot CNVs and export CNV table
    include: "rules/report.smk"

# Get final CNV table and reports
_multiqc_target = (
    [] if config['params'].get('bam-input', False) else ["cleaned/multiqc-report.html"]
)
_include_samplot = bool(config.get('params', {}).get('report', {}).get('include-samplot', False))
_samplot_sample_targets = (
    expand("res/report/samplot/{sample}", sample = config['global']['sample-names'])
    if _include_samplot else []
)
_samplot_recurrent_target = (
    ["res/report/samplot/recurrentCNVs"]
    if (_include_samplot and config['params']['species'] == 'human'
        and config.get('settings', {}).get('recurrent', False))
    else []
)

if config['params'].get('single-cell', False):
    rule all:
        input:
            cnaMatrix = "cnaMatrix.txt",
            report = "res/report/CNVPipe_sc_report.html",
            multiqc = _multiqc_target,
        message:
            "Single-cell CNV calling and reporting completed!"
else:
    if config['params']['species'] != 'human':
        rule all:
            input:
                expand("res/CNVpipe/{sample}.bed", sample = config['global']['sample-names']),
                "res/report/CNVPipe_report.html",
                _samplot_sample_targets,
                _multiqc_target,
    else:
        rule all:
            input:
                "res/report/CNVPipe_report.html",
                _samplot_sample_targets,
                _samplot_recurrent_target,
                _multiqc_target,
