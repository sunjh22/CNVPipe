#!/usr/bin/env python3
"""Count reads per genomic bin for single-cell CNV analysis."""

import os
import statistics
import sys
import pysam


def extract_sample_name(bam_path):
    base = os.path.basename(bam_path)
    if base.endswith('.bam'):
        return base[:-len('.bam')]
    return os.path.splitext(base)[0]


if __name__ == '__main__':
    if len(sys.argv) != 5:
        sys.exit("Usage: python countReads.py <bamFile> <boundaryFile> <countsFile> <statsFile>")

    inputBam = sys.argv[1]
    inputBins = sys.argv[2]
    outputCount = sys.argv[3]
    outputStat = sys.argv[4]

    samplename = extract_sample_name(inputBam)

    with open(inputBins, 'r') as f:
        bins = [x.strip().split('\t')[:4] for x in f if x.strip() and not x.startswith('chrom')]

    count = []
    with pysam.AlignmentFile(inputBam, 'rb') as bamfile:
        for b in bins:
            tmp_count = sum(1 for _ in bamfile.fetch(b[0], start=int(b[1]), end=int(b[3])))
            count.append(tmp_count)

    countSum = sum(count)
    countMedian = statistics.median(count) if count else 0

    with open(outputCount, 'w') as f:
        print('chrom\tstart\tabsStart\tcount', file=f)
        for i in range(len(bins)):
            print('\t'.join(bins[i][:3]), count[i], sep='\t', file=f)

    # Write per-sample stats file (tracked as explicit Snakemake output, no shared-file race).
    with open(outputStat, 'w') as f:
        print(samplename, countSum, countMedian, sep='\t', file=f)
