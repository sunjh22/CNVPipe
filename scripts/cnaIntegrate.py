#!/usr/bin/env python3
"""Integrate single-cell CNA profiles into a combined matrix for CNVPipe."""

from collections import defaultdict
import os
import sys


def extract_sample_name(cna_path):
    base = os.path.basename(cna_path)
    if base.endswith('.cna.txt'):
        return base[:-len('.cna.txt')]
    return os.path.splitext(base)[0]


cna_files = list(snakemake.input.cna)
stat_files = list(snakemake.input.stats)
outputfile = snakemake.output[0]
min_reads = float(getattr(snakemake.params, "min_reads", 700000))
min_median_count = float(getattr(snakemake.params, "min_median_count", 35))

passing_samples = set()
for stat_file in stat_files:
    with open(stat_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            fields = line.split('\t')
            sample = fields[0]
            totalReads = float(fields[1])
            medianCount = float(fields[2])
            if totalReads > min_reads and medianCount > min_median_count:
                passing_samples.add(sample)

chrInfo = defaultdict(list)
chrInfo['chr'].append('chr')
chrInfo['pos'].append('pos')

matrix = []
coords_recorded = False
integrated_count = 0

for cna_path in cna_files:
    node = extract_sample_name(cna_path)
    if node not in passing_samples:
        print(
            f"Sample {node} does not pass QC thresholds "
            f"(totalReads > {min_reads:g} and medianCount > {min_median_count:g})"
        )
        continue
    print("Sample processing:", node)
    temp = [node]
    cn_idx = 8
    with open(cna_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            fields = line.split('\t')
            if fields[0] == 'chrom':
                if 'cn' in fields:
                    cn_idx = fields.index('cn')
                continue
            # Exclude chromosome Y (encoded as 24)
            if fields[0] == '24':
                continue
            if not coords_recorded:
                chrInfo['chr'].append(fields[0])
                chrInfo['pos'].append(fields[1])
            integerCN = int(round(float(fields[cn_idx])))
            temp.append(integerCN)
    if not coords_recorded:
        matrix.append(chrInfo['chr'])
        matrix.append(chrInfo['pos'])
        coords_recorded = True
    matrix.append(temp)
    integrated_count += 1

t_matrix = list(zip(*matrix)) if matrix else []

with open(outputfile, 'w') as f:
    if not t_matrix:
        print('chr\tpos', file=f)
        print("WARNING: 0 single-cell samples passed QC thresholds; wrote empty cnaMatrix.", file=sys.stderr)
    else:
        for row in t_matrix:
            print(*row, sep='\t', file=f)

print(f'Totally {integrated_count} samples are integrated')
