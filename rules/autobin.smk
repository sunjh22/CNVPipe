# =================================================================================================
#     Determine optimal bin size for CNV calling by read depth
# =================================================================================================

# Estimate optimal CNV calling resolution based on the sample with median number of reads
# This rule cannot be integrated into the whole pipeline, which means if we want to use bin size
# determined by CNVPipe, we need to run CNVPipe twice, the first step calculates the bin
# size and store it into a file, the second step read that file and get bin size.
checkpoint autobinBydepth:
    input:
        get_sample_bai(config['global']['sample-names']),
        bam = get_sample_bam(config['global']['sample-names']),
    output:
        "logs/autobin/binsize.txt",
    params:
        access = ("-g " + config['data']['access'] if config['data'].get('access') else ""),
        absPath = config['params']['absPath'],
    log:
        "logs/autobin/estimateBinSize.log"
    conda:
        "../envs/cnvkit.yaml"
    shell:
        "PYTHONNOUSERSITE=1 python {params.absPath}/scripts/autobin.py {input.bam} {params.access} -l {log} -o {output}"

if os.path.isfile("logs/autobin/binsize.txt"):
    with open("logs/autobin/binsize.txt", 'r') as f:
        config['params']['binSize'] = int(f.readline().strip())
    print(f"Using auto-determined bin size: {config['params']['binSize']}")