#!/usr/bin/env python3

# Merge CNV calling results from 5 tools, assign 'accumulative Score' (1. AS).

from utils import readCNVFile, mergeCNVFromTools

sample = snakemake.wildcards.sample
outputFile = snakemake.output[0]
cnvs = []

if snakemake.params.flag == 'high':
    cnvfiles = list(snakemake.input[:5])
    cnvtools = ['smoove', 'delly', 'cnvkit', 'cnvpytor', 'mops']
elif snakemake.params.flag == 'median':
    cnvfiles = list(snakemake.input[:5])
    cnvtools = ['mops', 'cnvkit', 'delly', 'cnvpytor', 'smoove']
elif snakemake.params.flag == 'low':
    cnvfiles = list(snakemake.input[:3])
    cnvtools = ['mops', 'cnvkit', 'cnvpytor']
else:
    raise ValueError(f"Unknown merge depth flag: {snakemake.params.flag!r}")

print('Merging CNV results from: ', cnvfiles)
for i, cnvfile in enumerate(cnvfiles):
    for cnv in readCNVFile(cnvfile, 'merge'):
        cnv.append(cnvtools[i])
        # five columns in cnvs: chr, start, end, cn, tool
        cnvs.append(cnv)

mergedCnvs = mergeCNVFromTools(cnvs, min_threshold=0.75, max_threshold=0.95)

with open(outputFile, 'w') as f:
    print('chromosome', 'start', 'end', 'cn', 'tools', 'toolNum', 'accumScore', 'sample', sep='\t', file=f)
    for cnv in mergedCnvs:
        print(*cnv, sample, sep='\t', file=f)


