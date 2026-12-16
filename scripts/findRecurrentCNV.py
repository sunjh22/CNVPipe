#!/usr/bin/env python3
# Find recurrent CNVs among all samples

import os
from utils import mergeCNVFromTools


def _extract_sample_name(filepath):
    base = os.path.basename(filepath)
    if base.endswith('.bed'):
        return base[:-len('.bed')]
    return base


def _col_index(col_map, candidates, default):
    for name in candidates:
        if name in col_map:
            return col_map[name]
    return default


def getCNVs(inputFiles):
    new_cnvs = []
    for inputFile in inputFiles:
        with open(inputFile, 'r') as f:
            sample = _extract_sample_name(inputFile)
            col_map = {}
            for line in f:
                line = line.rstrip('\r\n')
                if not line:
                    continue
                fields = line.split('\t')
                if fields[0].lower() in ('chrom', 'chromosome'):
                    col_map = {name.lower(): idx for idx, name in enumerate(fields)}
                    continue
                idx_ds = _col_index(col_map, ('ds', 'dupholdscore'), 6)
                idx_tn = _col_index(col_map, ('toolnum',), 11)
                idx_cf = _col_index(col_map, ('cnvfilter',), 13)
                idx_gs = _col_index(col_map, ('gs', 'goodscore'), 14)

                chrom = fields[0]
                start = int(fields[1])
                end = int(fields[2])
                cn = int(fields[3])
                dupScore = int(float(fields[idx_ds]))
                toolNum = int(fields[idx_tn])
                cnvfilter = fields[idx_cf]
                goodScore = int(float(fields[idx_gs]))
                if toolNum >= 2 and cnvfilter == 'True' and dupScore >= 80 and goodScore >= 80:
                    new_cnv = [chrom, start, end, cn, sample]
                    new_cnvs.append(new_cnv)

    return new_cnvs


def main(inputFiles, outputFile, sampleNumThe=5):
    mergedCnvs = mergeCNVFromTools(getCNVs(inputFiles))

    with open(outputFile, 'w') as f:
        print('chromosome', 'start', 'end', 'cn', 'samples', 'sampleNum', 'accumScore', sep='\t', file=f)
        for cnv in mergedCnvs:
            sampleNum = cnv[5]
            if sampleNum < int(sampleNumThe):
                continue
            print(*cnv, sep='\t', file=f)


if __name__ == '__main__':

    inputFiles = snakemake.input
    outputFile = snakemake.output[0]
    sampleNumThe = snakemake.params.sampleNumThe  # threshold of the number of samples to keep the recurrent CNVs

    main(inputFiles, outputFile, sampleNumThe=sampleNumThe)
