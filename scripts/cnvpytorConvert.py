#!/usr/bin/env python3

# Convert cnvpytor output into a BED-format CNV list with basic quality filtering.

inputfile = snakemake.input[0]
outputfile = snakemake.output[0]

with open(inputfile, 'r') as f, open(outputfile, 'w') as g:
    print('chromosome', 'start', 'end', 'cn', 'log2', 'evalue|pN|dG', sep='\t', file=g)
    for line in f:
        line = line.strip().split('\t')
        if len(line) < 11 or ':' not in line[1]:
            continue
        chrom, span = line[1].rsplit(':', 1)
        if '-' not in span:
            continue
        start_str, end_str = span.split('-', 1)
        start, end = int(start_str), int(end_str)
        if end <= start:
            continue
        depth = float(line[3])
        cn = round(depth * 2)
        evalue1 = float(line[4])
        evalue2 = float(line[5])
        evalue = max(evalue1, evalue2)
        q0 = float(line[8])
        pN = float(line[9])
        dG = int(float(line[10]))
        if cn != 2 and evalue < 0.00001 and q0 < 0.5 and pN < 0.5 and dG > 10000:
            print(chrom, start, end, cn, depth, '|'.join(str(x) for x in [evalue, pN, dG]),
                  sep='\t', file=g)

