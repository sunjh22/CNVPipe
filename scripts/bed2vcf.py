#!/usr/bin/env python3
# Transform merged CNV list from bed format into vcf format for duphold analysis

import sys
from datetime import date
import os


def readChrLength(infile):
    chrLength = {}
    with open(infile, 'r') as f:
        for x in f:
            x = x.strip()
            if not x:
                continue
            fields = x.split('\t')
            chrLength[fields[0]] = int(fields[1])
    return chrLength


def extract_sample_name(bed_path):
    base = os.path.basename(bed_path)
    for suffix in ('.merged.bed', '.bed'):
        if base.endswith(suffix):
            return base[:-len(suffix)]
    return base


if __name__ == "__main__":

    inputBedFile = sys.argv[1]      # a CNV bed file after merging, say test.merged.bed
    inputFaiFile = sys.argv[2]      # fasta index, say hg38.fa.fai
    outputVcfFile = sys.argv[3]     # output CNV vcf file, say test.vcf

    today = date.today().strftime("%Y%m%d")
    chrLength = readChrLength(inputFaiFile)
    sample = extract_sample_name(inputBedFile)

    with open(outputVcfFile, 'w') as Out:
        print('##fileformat=VCF4.2', file=Out)
        print('##fileDate={:s}'.format(today), file=Out)
        print('##FILTER=<ID=PASS,Description="All filters passed">', file=Out)
        print('##ALT=<ID=DUP,Description="Copy number gain">', file=Out)
        print('##ALT=<ID=DEL,Description="Copy number loss">', file=Out)
        print('##INFO=<ID=END,Number=1,Type=Integer,Description="End position of CNV">', file=Out)
        print('##INFO=<ID=TN,Number=1,Type=Integer,Description="Number of tools overlapped for this CNV">', file=Out)
        print('##INFO=<ID=TNa,Number=1,Type=String,Description="Name of tools overlapped for this CNV">', file=Out)
        print('##INFO=<ID=SAMPLE,Number=1,Type=String,Description="Sample name">', file=Out)
        print('##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Integer copy number">', file=Out)
        print('##FORMAT=<ID=AS,Number=1,Type=Float,Description="Accumulated overlapped fraction/score, the bigger this value, the more confidence of CNV">', file=Out)
        ref_path = os.path.splitext(inputFaiFile)[0]
        print(f'##reference={ref_path}', file=Out)

        for key, length in chrLength.items():
            print('##contig=<ID={:s},length={:d}>'.format(key, length), file=Out)

        print('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT', sample, sep='\t', file=Out)

        id_num = 0
        with open(inputBedFile, 'r') as f:
            for x in f:
                x = x.strip()
                if not x or x.startswith('chrom'):
                    continue
                fields = x.split('\t')
                chrom = fields[0]
                pos = max(1, int(fields[1]))
                end = int(fields[2])     # bed to vcf, end minus 1 clamped >= pos
                vcf_end = max(pos, end - 1)
                cn = int(fields[3])
                tools = fields[4]
                toolNum = int(fields[5])
                accumScore = float(fields[6])
                spl = fields[7]
                id_num += 1
                ref = 'N'
                alt = 'DUP' if cn > 2 else 'DEL'
                qual = 1000
                filt = 'PASS'
                print(chrom, pos, '{:0>3d}'.format(id_num), ref, alt, qual, filt,
                      'END={:d};TNa={:s};TN={:d};SAMPLE={:s}'.format(vcf_end, tools, toolNum, spl), 'CN:AS',
                      "{:d}:{:.1f}".format(cn, accumScore), sep='\t', file=Out)


