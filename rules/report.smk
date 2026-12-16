# =================================================================================================
#     Plot CNVs and export CNV table
# =================================================================================================

# TODO 
# 1. For single sampl: a diagram plot showing all CNVs, a dot plot showing the reads distribution of
# top10 (by default) CNVs with the highest overall score, a dot plot showing the SNP BAF in top10
# CNVs.
# 2. For recurrent CNVs, a dot plot showing the reads distribution of 8 samples in the CNV regions;
# a dot plot showing the SNP BAF in the CNV regions

def _get_single_sample_cnv(wildcards):
    if config["params"]["species"] == "human":
        return f"res/CNVPipe/{wildcards.sample}.priority.bed"
    return f"res/CNVpipe/{wildcards.sample}.bed"

def _get_control_bams():
    if config["global"]["control-sample-names"]:
        ctrl = config["global"]["control-sample-names"][0]
        return [f"mapped/{ctrl}.bam", f"mapped/{ctrl}.bam.bai"]
    return []

ruleorder: plot_recurrent_cnvs > plot_single_sample

rule plot_single_sample:
    input:
        cnv = _get_single_sample_cnv,
        bam = "mapped/{sample}.bam",
        bai = "mapped/{sample}.bam.bai",
        control_bams = _get_control_bams(),
    output:
        report(
            directory("res/report/{sample}"),
            patterns=["{chrom}_{start}_{end}_{cnv}.png"],
            caption="../report/plotSingleSampleCNVs.rst",
            category="{sample}"
        ),
    params:
        control = (config["global"]["control-sample-names"][0] if
                    config["global"]["control-sample-names"] else
                    ""),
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
            directory("res/report/recurrentCNVs"),
            patterns=["{chrom}_{start}_{end}_{cnv}.png"],
            caption="../report/plotRecurrentCNVs.rst",
            category="Recurrent CNVs"
        ),
    params:
        control = (config["global"]["control-sample-names"][0] if
                    config["global"]["control-sample-names"] else ""),
    conda:
        "../envs/report.yaml"
    script:
        "../scripts/plotRecurrentCNVs.py"
