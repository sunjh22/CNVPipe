# =================================================================================================
#     Single-cell: Count reads, segment, integrate integer copy number
# =================================================================================================

rule counts:
    input:
        bam = "mapped/{sample}.bam",
        bai = "mapped/{sample}.bam.bai",
    output:
        counts = "counts/{sample}.varbin.txt",
        stats = "counts/{sample}.stats.txt",
    params:
        absPath = config['params']['absPath'],
        boundary = config['data']['bin-boundary'],
    conda:
        "../envs/pysam.yaml"
    shell:
        "python {params.absPath}/scripts/countReads.py {input.bam} {params.boundary} {output.counts} {output.stats}"

rule segment:
    input:
        rules.counts.output.counts,
    output:
        cna = "segment/{sample}.cna.txt",
        ploidy = "segment/{sample}.ploidy.txt",
    params:
        absPath = config['params']['absPath'],
        boundary = config['data']['bin-boundary'],
        ploidy = config['params'].get('ploidy', '2'),
        badBins = config['data'].get('bad-bins', ''),
    log:
        "logs/segment/{sample}.rscript.log"
    conda:
        "../envs/pysam.yaml"
    shell:
        "Rscript {params.absPath}/scripts/cbs.plot.r {params.boundary} {input} {output.cna} "
        "{output.ploidy} \"{params.ploidy}\" \"{params.badBins}\" 1>{log} 2>&1"

rule integrate:
    input:
        cna = expand("segment/{sample}.cna.txt", sample = config['global']['sample-names']),
        stats = expand("counts/{sample}.stats.txt", sample = config['global']['sample-names']),
    output:
        "cnaMatrix.txt",
    script:
        "../scripts/cnaIntegrate.py"
