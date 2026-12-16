# =================================================================================================
#     SNP calling by GATK
# =================================================================================================

# Use GATK to call vcf with single-sample mode, for data with over 10x depth.
# HaplotypeCaller is the most time consuming step
rule gatk_haplotypeCaller:
    input:
        "mapped/{sample}.bam.bai",
        fai = config['data']['genome'] + ".fai",
        ref_dict = genome_dict(),
        bam = "mapped/{sample}.bam",
    output:
        vcf = "temp/gatk/{sample}.raw_variants.vcf.gz",
    params:
        ref = config['data']['genome'],
        dbsnp = config['data'].get('gatk-dbsnp', ''),
        java_heap = config.get('params', {}).get('gatk', {}).get('java-heap-hc', '20'),
    threads: 2
    log:
        "logs/gatk/{sample}.haplotypeCaller.log"
    benchmark:
        "benchmarks/gatk/{sample}.haplotypeCaller.bench"
    conda:
        "../envs/pre-processing.yaml"
    shell:
        "gatk --java-options \"-Xms{params.java_heap}G -Xmx{params.java_heap}G -XX:ParallelGCThreads={threads}\" "
        "HaplotypeCaller -R {params.ref} -I {input.bam} -O {output.vcf} "
        "--dbsnp {params.dbsnp} >{log} 2>&1"

rule gatk_variantRecalibrator:
    input:
        rules.gatk_haplotypeCaller.output.vcf,
    output:
        recal = "temp/gatk/{sample}.recal",
        tranches = "temp/gatk/{sample}.tranches",
        rscript = "temp/gatk/{sample}.plots.R",
    params:
        ref = config['data']['genome'],
        java_heap = config.get('params', {}).get('gatk', {}).get('java-heap', '4'),
        hapmap = config['data'].get('gatk-hapmap', ''),
        omni = config['data'].get('gatk-omni', ''),
        geno1000 = config['data'].get('gatk-1000g', ''),
    threads: 2
    log:
        "logs/gatk/{sample}.variantRecalibrator.log"
    benchmark:
        "benchmarks/gatk/{sample}.variantRecalibrator.bench"
    conda:
        "../envs/pre-processing.yaml"
    shell:
        "gatk --java-options \"-Xms{params.java_heap}G -Xmx{params.java_heap}G -XX:ParallelGCThreads={threads}\" "
        "VariantRecalibrator "
        "-R {params.ref} -V {input} "
        "--resource:hapmap,known=false,training=true,truth=true,prior=15.0 {params.hapmap} "
        "--resource:omni,known=false,training=true,truth=false,prior=12.0 {params.omni} "
        "--resource:1000G,known=false,training=true,truth=false,prior=10.0 {params.geno1000} "
        "-an MQ -an MQRankSum -an QD -an ReadPosRankSum -an FS -an SOR -mode SNP "
        "--max-gaussians 4 "
        "-O {output.recal} --tranches-file {output.tranches} --rscript-file {output.rscript} "
        ">{log} 2>&1"

rule gatk_applyVQSR:
    input:
        vcf = rules.gatk_haplotypeCaller.output.vcf,
        recal = rules.gatk_variantRecalibrator.output.recal,
        tranches = rules.gatk_variantRecalibrator.output.tranches,
    output:
        "snps/gatk/{sample}.vqsr.vcf.gz",
    params:
        ref = config['data']['genome'],
        java_heap = config.get('params', {}).get('gatk', {}).get('java-heap', '4'),
    threads: 2
    log:
        "logs/gatk/{sample}.vqsr.log"
    benchmark:
        "benchmarks/gatk/{sample}.vqsr.bench"
    conda:
        "../envs/pre-processing.yaml"
    shell:
        "gatk --java-options \"-Xms{params.java_heap}G -Xmx{params.java_heap}G -XX:ParallelGCThreads={threads}\" "
        "ApplyVQSR "
        "-R {params.ref} -V {input.vcf} -O {output} "
        "--truth-sensitivity-filter-level 99.9 --create-output-variant-index true "
        "--tranches-file {input.tranches} --recal-file {input.recal} -mode SNP >{log} 2>&1"

localrules: all_gatk

rule all_gatk:
    input:
        expand("snps/gatk/{sample}.vqsr.vcf.gz", sample = config['global']['sample-names']),
