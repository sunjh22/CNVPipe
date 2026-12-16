#!/usr/bin/env python3

import os
from bisect import bisect_left, bisect_right
from collections import defaultdict
from utils import readCNVFile


def index_by_chrom(region_list):
    """Build per-chromosome sorted interval index with prefix-max ends for O(log N + k) overlap queries."""
    grouped = defaultdict(list)
    for region in region_list:
        s, e = int(region[1]), int(region[2])
        if e > s:
            grouped[region[0]].append((s, e))

    index = {}
    for chrom, ivs in grouped.items():
        ivs.sort()
        starts = [iv[0] for iv in ivs]
        ends = [iv[1] for iv in ivs]
        prefix_max_end = []
        running_max = 0
        for e in ends:
            if e > running_max:
                running_max = e
            prefix_max_end.append(running_max)
        index[chrom] = (starts, ends, prefix_max_end)
    return index


def load_optional_regions(filepath, tool):
    if filepath and os.path.isfile(filepath):
        return index_by_chrom(readCNVFile(filepath, tool=tool))
    return {}


def calculateOverlapScore(target_cnv, region_index, reciprocal_prop=0.3):
    """
    Calculate the accumulative overlap between a target CNV and indexed reference regions.
    Only regions with > reciprocal_prop reciprocal overlap with target CNV are counted.
    Return a score where 100 means no overlap at all.
    """
    chrom = target_cnv[0]
    q_start = int(target_cnv[1])
    q_end = int(target_cnv[2])
    q_len = q_end - q_start
    assert q_len > 0, "The length of CNV is less than 0, please check input CNVs"

    accumLen = 0
    i = 0

    entry = region_index.get(chrom)
    if entry is not None:
        starts, ends, prefix_max_end = entry
        hi = bisect_left(starts, q_end)
        lo = bisect_right(prefix_max_end, q_start, 0, hi)
        for idx in range(lo, hi):
            r_end = ends[idx]
            if r_end > q_start:
                r_start = starts[idx]
                overlap = min(q_end, r_end) - max(q_start, r_start)
                prop1 = round(overlap / q_len, 2)
                prop2 = round(overlap / (r_end - r_start), 2)
                if min(prop1, prop2) > reciprocal_prop:
                    i += 1
                    accumLen += overlap

    accumProp = round(accumLen * 100 / q_len)
    score = 100 - accumProp - i * 2
    return score


if __name__ == "__main__":

    inputFile = snakemake.input[0]
    badListFile = snakemake.params.badList       # centromere, telomere etc.
    lowMapFile = snakemake.params.lowMapList     # low mappable regions
    normalCNVFile = snakemake.params.normalList  # common SVs in normal population
    outputFile = snakemake.output[0]

    bad_index = load_optional_regions(badListFile, tool='Bad')
    lowMap_index = load_optional_regions(lowMapFile, tool='Bad')
    normal_index = load_optional_regions(normalCNVFile, tool='Normal')

    with open(inputFile, 'r') as f, open(outputFile, 'w') as g:
        print('chrom\tstart\tend\tcn\tcnv\tAS\tDS\tdhfc\tdhbfc\tdhffc\ttools\ttoolNum\tgc\tCNVfilter\tGS\tMS\tNS', file=g)
        for x in f:
            line = x.rstrip('\r\n')
            if not line or line.startswith('chrom'):
                continue
            cnv = line.split('\t')[:3]
            bad_score = calculateOverlapScore(cnv, bad_index, reciprocal_prop=0.3)
            map_score = calculateOverlapScore(cnv, lowMap_index, reciprocal_prop=0.3)
            normal_score = calculateOverlapScore(cnv, normal_index, reciprocal_prop=0.5)
            print(line, bad_score, map_score, normal_score, sep='\t', file=g)


    