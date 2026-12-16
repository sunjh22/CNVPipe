#!/usr/bin/env python3
### Score CNV region by DHFFC and DHBFC from duphold

import math


def _parse_float(val):
    if val in ('.', '', 'NA', 'nan', 'NaN'):
        return None
    v = float(val)
    return None if math.isnan(v) else v


inputFile = snakemake.input[0]
outputFile = snakemake.output[0]

with open(inputFile, 'r') as f, open(outputFile, 'w') as g:
    print('chromosome\tstart\tend\tcn\tcnv\taccumScore\tdupholdScore\tdhfc\tdhbfc\tdhffc\ttoolName\ttoolNum\tgc\tsample', file=g)
    for line in f:
        line = line.strip()
        if not line:
            continue
        x = line.split('\t')
        chrom, start, end = x[:3]
        cn = int(x[3])
        aScore = float(x[4])
        dhfc = _parse_float(x[5])
        dhbfc = _parse_float(x[6])
        dhffc = _parse_float(x[7])
        toolName = x[8]
        toolNum = x[9]
        gc = _parse_float(x[10])
        spl = x[11]
        if cn < 2:
            cnv = 'deletion'
            if dhffc is None:
                score = 0
            elif dhffc <= 0.5:
                score = 100
            elif 0.5 < dhffc <= 0.7:
                score = 80
            elif 0.7 < dhffc < 0.99:
                score = 50
            else:
                score = 0
        else:
            cnv = 'duplication'
            if dhbfc is None:
                score = 0
            elif dhbfc >= 1.5:
                score = 100
            elif 1.3 <= dhbfc < 1.5:
                score = 80
            elif 1.01 < dhbfc < 1.3:
                score = 50
            else:
                score = 0
        print(
            chrom, start, end, cn, cnv, aScore, score,
            0.0 if dhfc is None else dhfc,
            0.0 if dhbfc is None else dhbfc,
            0.0 if dhffc is None else dhffc,
            toolName, toolNum,
            0.0 if gc is None else gc,
            spl, sep='\t', file=g
        )
