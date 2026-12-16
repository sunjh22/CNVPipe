# =================================================================================================
#     Clean reads by fastp
# =================================================================================================

def get_fastq(wildcards):
    """Get fastq files of given sample."""
    sample = wildcards.sample
    cols = [c for c in ("fq1", "fq2") if c in _samples_df.columns]
    fastqs = _samples_df.loc[(sample), cols].dropna()
    if len(fastqs) == 2:
        return {"r1": fastqs.fq1, "r2": fastqs.fq2}
    else:
        return {"r1": fastqs.fq1}

def is_single_end(sample, **kargs):
    """Return True if sample-unit is single end."""
    if "fq2" not in _samples_df.columns:
        return True
    return pd.isnull(_samples_df.loc[(sample), "fq2"])

def unpack_fastq_files(wildcards):
    return list(get_fastq(wildcards).values())

# The efficiency of fastp reaches limit at 6 threads
# Avoid ambiguity between PE and SE output patterns.
ruleorder: clean_reads_pe > clean_reads_se

rule clean_reads_se:
    input:
        unpack_fastq_files,
    output:
        trimmed = (
            "cleaned/{sample}.fq.gz"
            if config.get('settings', {}).get('keep-intermediate', {}).get('fastp', False)
            else temp("cleaned/{sample}.fq.gz")
        ),
        html = "cleaned/{sample}-se-fastp.html",
        json = "cleaned/{sample}-se-fastp.json",
    log:
        "logs/fastp/{sample}-se.log"
    benchmark:
        "benchmarks/fastp/{sample}-se.bench"
    threads:
        config["params"]["fastp"]["threads"]
    conda:
        "../envs/fastp.yaml"
    shell:
        "(fastp --thread {threads} --in1 {input} "
        "--out1 {output.trimmed} --html {output.html} --json {output.json}) > {log} 2>&1"

rule clean_reads_pe:
    input:
        unpack_fastq_files,
    output:
        trimmed = (
            ["cleaned/{sample}_1.fq.gz", "cleaned/{sample}_2.fq.gz"]
            if config.get('settings', {}).get('keep-intermediate', {}).get('fastp', False)
            else temp(["cleaned/{sample}_1.fq.gz", "cleaned/{sample}_2.fq.gz"])
        ),
        html = "cleaned/{sample}-pe-fastp.html",
        json = "cleaned/{sample}-pe-fastp.json",
    log:
        "logs/fastp/{sample}-pe.log"
    benchmark:
        "benchmarks/fastp/{sample}-pe.bench"
    threads:
        config["params"]["fastp"]["threads"]
    conda:
        "../envs/fastp.yaml"
    shell:
        "(fastp --thread {threads} --in1 {input[0]} --in2 {input[1]} "
        "--out1 {output.trimmed[0]} --out2 {output.trimmed[1]} "
        "--html {output.html} --json {output.json}) > {log} 2>&1"

# Get quality report for cleaned reads by multiqc
rule multiqc_report:
    input:
        json = [
            f"cleaned/{s}-se-fastp.json" if is_single_end(s) else f"cleaned/{s}-pe-fastp.json"
            for s in config["global"]["all-sample-names"]
        ],
    output:
        report("cleaned/multiqc-report.html", caption="../report/qcReport.rst", category="QC"),
    conda:
        "../envs/multiqc.yaml"
    shell:
        "multiqc --force -d cleaned/ -n multiqc-report -o cleaned/ -q"

localrules: all_fastp

rule all_fastp:
    input:
        cleaned_reads = [
            f
            for s in config["global"]["all-sample-names"]
            for f in (
                [f"cleaned/{s}.fq.gz"]
                if is_single_end(s)
                else [f"cleaned/{s}_1.fq.gz", f"cleaned/{s}_2.fq.gz"]
            )
        ],
        report = "cleaned/multiqc-report.html",

# Get cleaned reads no matter single-end or paired-end
def get_cleaned_reads(wildcards):
    if is_single_end(wildcards.sample):
        return ["cleaned/{sample}.fq.gz".format(sample=wildcards.sample)]
    else:
        return expand("cleaned/{sample}_{pair}.fq.gz", pair=[1, 2], sample=wildcards.sample)
