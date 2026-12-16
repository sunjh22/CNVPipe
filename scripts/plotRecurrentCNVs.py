#!/usr/bin/env python3

import os
from utils import readCNV2DataFrame, samplotPlot

cnvFile = snakemake.input[0]
control = snakemake.params.control
dpi = getattr(snakemake.params, 'dpi', 200)
out_dir = snakemake.output[0]

# Always create output directory so Snakemake succeeds even when 0 recurrent CNVs exist
os.makedirs(out_dir, exist_ok=True)

cnv_df = readCNV2DataFrame(cnvFile, recurrent=True)
for _index, row in cnv_df.iterrows():
    smp_name = [s for s in str(row['samples']).split(',') if s][:10]
    if not smp_name:
        continue
    samplotPlot([row['chrom'], row['start'], row['end'], row['cnv']], smp_name, control, recurrent=True, out_dir=out_dir, dpi=dpi)


