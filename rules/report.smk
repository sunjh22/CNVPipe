# =================================================================================================
#     Bulk WGS Visualization & Interactive HTML Report
# =================================================================================================

_report_cfg = config.get("params", {}).get("report", {})
_is_human = config["params"]["species"] == "human"
_is_bam_input = bool(config["params"].get("bam-input", False))
_is_recurrent = bool(config.get("settings", {}).get("recurrent", False)) and _is_human
_use_gatk_snp = bool(config.get("settings", {}).get("gatk-snp", False)) and config["params"]["binSize"] < 4000
_include_baf = bool(_report_cfg.get("include-baf", True))
_include_samplot = bool(_report_cfg.get("include-samplot", False))


def _get_single_sample_cnv(wildcards):
    if _is_human:
        return f"res/CNVPipe/{wildcards.sample}.priority.bed"
    return f"res/CNVpipe/{wildcards.sample}.bed"


def _get_control_bams():
    if config["global"]["control-sample-names"]:
        ctrl = config["global"]["control-sample-names"][0]
        return [f"mapped/{ctrl}.bam", f"mapped/{ctrl}.bam.bai"]
    return []


def _get_fastp_jsons():
    if _is_bam_input:
        return []
    return [
        f"cleaned/{s}-se-fastp.json" if is_single_end(s) else f"cleaned/{s}-pe-fastp.json"
        for s in config["global"]["all-sample-names"]
    ]


def _get_snp_vcfs():
    if not (_is_human and _include_baf):
        return []
    if _use_gatk_snp:
        return expand("snps/gatk/{sample}.vqsr.vcf.gz", sample=config["global"]["sample-names"])
    return expand("snps/freebayes/{sample}.snp.vcf", sample=config["global"]["sample-names"])


# 1. Aggregate cohort QC, filtering funnel, caller concordance, phenotype metadata, and CNV tables
rule collect_report_metrics:
    input:
        final_cnvs = (
            expand("res/CNVPipe/{sample}.bed", sample=config["global"]["sample-names"])
            + expand("res/CNVPipe/{sample}.priority.bed", sample=config["global"]["sample-names"])
            if _is_human
            else expand("res/CNVpipe/{sample}.bed", sample=config["global"]["sample-names"])
        ),
        merged = expand("res/merge/{sample}.merged.bed", sample=config["global"]["sample-names"]),
        duphold = expand("res/duphold/{sample}.bed", sample=config["global"]["sample-names"]),
        cnvfilter = (
            expand("res/cnvfilter/{sample}.bed", sample=config["global"]["sample-names"])
            if _is_human else []
        ),
        fastp_jsons = _get_fastp_jsons(),
        recurrent = ["res/recurrent/recurrent.bed"] if _is_recurrent else [],
        fai = config["data"]["genome"] + ".fai",
        phenotype = [config["data"]["phenotype"]] if config["data"].get("phenotype") else [],
    output:
        metrics = "res/report/tables/report_metrics.json",
        cohort_summary = "res/report/tables/cohort_summary.tsv",
        all_cnvs = "res/report/tables/all_cnvs_annotated.tsv",
        funnel = "res/report/tables/filtering_funnel.tsv",
    params:
        samples = config["global"]["sample-names"],
        controls = config["global"]["control-sample-names"],
        species = config["params"]["species"],
        genome_build = config.get("params", {}).get("genome-build", "hg38"),
        bin_size = config["params"]["binSize"],
        bam_input = _is_bam_input,
        gatk_snp = bool(config.get("settings", {}).get("gatk-snp", False)),
        recurrent = _is_recurrent,
        include_samplot = _include_samplot,
        fai = config["data"]["genome"] + ".fai",
        phenotype = config["data"].get("phenotype", ""),
    log:
        "logs/report/collect_metrics.log"
    conda:
        "../envs/report_builder.yaml"
    script:
        "../scripts/collectReportMetrics.py"


# 2. Generate publication-ready cohort figures, karyograms, and 3-track regional evidence plots
rule plot_bulk_figures:
    input:
        metrics = rules.collect_report_metrics.output.metrics,
        all_cnvs = rules.collect_report_metrics.output.all_cnvs,
        bams = get_sample_bam(config["global"]["sample-names"]),
        bais = get_sample_bai(config["global"]["sample-names"]),
        control_bams = _get_control_bams(),
        vcfs = _get_snp_vcfs(),
        samplots = (
            expand("res/report/samplot/{sample}", sample=config["global"]["sample-names"])
            if _include_samplot else []
        ),
    output:
        manifest = "res/report/figures/figures_manifest.json",
    params:
        abs_path = config["params"]["absPath"],
        top_n_plots = int(_report_cfg.get("top-n-plots", 10)),
        top_n_recurrent = int(_report_cfg.get("top-n-recurrent", 15)),
        dpi = int(_report_cfg.get("dpi", 200)),
        plot_format = str(_report_cfg.get("plot-format", "png")),
        include_baf = _include_baf,
        gatk_snp = bool(config.get("settings", {}).get("gatk-snp", False)),
    threads:
        int(_report_cfg.get("threads", 4))
    log:
        "logs/report/plot_bulk_figures.log"
    conda:
        "../envs/report_builder.yaml"
    script:
        "../scripts/plotBulkFigures.py"


# 3. Assemble self-contained interactive HTML report
rule build_bulk_report:
    input:
        metrics = rules.collect_report_metrics.output.metrics,
        all_cnvs = rules.collect_report_metrics.output.all_cnvs,
        manifest = rules.plot_bulk_figures.output.manifest,
    output:
        html = report("res/report/CNVPipe_report.html", caption="../report/bulkReport.rst", category="CNVPipe Report"),
    params:
        template = os.path.join(config["params"]["absPath"], "report", "templates", "bulk_report.html"),
    log:
        "logs/report/build_bulk_report.log"
    conda:
        "../envs/report_builder.yaml"
    script:
        "../scripts/buildBulkReport.py"


# Optional auxiliary samplot SV read-pair plots (enabled via params.report.include-samplot: True)
ruleorder: plot_recurrent_cnvs > plot_single_sample

rule plot_single_sample:
    input:
        cnv = _get_single_sample_cnv,
        bam = "mapped/{sample}.bam",
        bai = "mapped/{sample}.bam.bai",
        control_bams = _get_control_bams(),
    output:
        report(
            directory("res/report/samplot/{sample}"),
            patterns=["{chrom}_{start}_{end}_{cnv}.png"],
            caption="../report/plotSingleSampleCNVs.rst",
            category="{sample}"
        ),
    params:
        control = (config["global"]["control-sample-names"][0] if
                    config["global"]["control-sample-names"] else
                    ""),
        dpi = int(_report_cfg.get("dpi", 200)),
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/plotCNVs.py"


rule plot_recurrent_cnvs:
    input:
        cnv = rules.recurrent_classifyCNV_convert.output,
        bams = get_sample_bam(config["global"]["sample-names"]),
        bais = get_sample_bai(config["global"]["sample-names"]),
        control_bams = _get_control_bams(),
    output:
        report(
            directory("res/report/samplot/recurrentCNVs"),
            patterns=["{chrom}_{start}_{end}_{cnv}.png"],
            caption="../report/plotRecurrentCNVs.rst",
            category="Recurrent CNVs"
        ),
    params:
        control = (config["global"]["control-sample-names"][0] if
                    config["global"]["control-sample-names"] else ""),
        dpi = int(_report_cfg.get("dpi", 200)),
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/plotRecurrentCNVs.py"

