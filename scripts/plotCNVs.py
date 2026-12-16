#!/usr/bin/env python3

import os
from utils import readCNV2DataFrame, samplotPlot

cnvFile = snakemake.input[0]
control = snakemake.params.control
dpi = getattr(snakemake.params, 'dpi', 200)
smp_name = snakemake.wildcards.sample
out_dir = snakemake.output[0]

# Always create output directory so Snakemake succeeds even when 0 CNVs are called
os.makedirs(out_dir, exist_ok=True)

cnv_df = readCNV2DataFrame(cnvFile)
for _index, row in cnv_df.iterrows():
    samplotPlot([row['chrom'], row['start'], row['end'], row['cnv']], [smp_name], control, out_dir=out_dir, dpi=dpi)



