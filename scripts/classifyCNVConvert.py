#!/usr/bin/env python3

import sys

normalBedFile = snakemake.input[0]
pathoBedFile = snakemake.input[1]
flag = snakemake.params[0]
outputFile = snakemake.output[0]

pathoCNV = {}
with open(pathoBedFile, 'r') as f:
    header_line = f.readline()
    dosage_idx = 42
    if header_line:
        header_cols = header_line.rstrip('\r\n').split('\t')
        for idx, col in enumerate(header_cols):
            if 'dosage-sensitive' in col.lower():
                dosage_idx = idx
                break
        # If the first line was not a header (unexpected), process it as data
        if header_cols and header_cols[0] != 'VariantID':
            f.seek(0)

    for line in f:
        line = line.rstrip('\r\n')
        if not line:
            continue
        cols = line.split('\t')
        if len(cols) < 7:
            continue
        cnv_key = (cols[1], cols[2], cols[3], cols[4])
        dosage_genes = cols[dosage_idx] if len(cols) > dosage_idx else ''
        pathoCNV[cnv_key] = [cols[5], cols[6], dosage_genes]

missing_patho_count = 0

with open(normalBedFile, 'r') as f, open(outputFile, 'w') as g:
    if flag == "before-recurrent":
        print('chrom\tstart\tend\tcn\tcnv\tAS\tDS\tdhfc\tdhbfc\tdhffc\ttools\ttoolNum\tgc\tcnvfilter\tGS\tMS\tNS\tpathogenicity\tPS\tdosageGene', file=g)
    elif flag == "after-recurrent":
        print('chrom\tstart\tend\tcn\tsamples\tsampleNum\taccumScore\tpathogenicity\tpathoScore\tdosageGene', file=g)
    else:
        raise ValueError('You must indicate that this script is used for "before-recurrent" or "after-recurrent".')
    for raw_line in f:
        line = raw_line.rstrip('\r\n')
        if not line or line.startswith('chrom'):
            continue
        fields = line.split('\t')
        chrom = fields[0] if fields[0].startswith('chr') else 'chr' + fields[0]
        cnv_type = 'DEL' if int(fields[3]) < 2 else 'DUP'
        cnv_key = (chrom, fields[1], fields[2], cnv_type)
        if cnv_key in pathoCNV:
            print(line, *pathoCNV[cnv_key], sep='\t', file=g)
        else:
            missing_patho_count += 1
            placeholder = ["Uncertain significance", "0.00", ""]
            print(line, *placeholder, sep='\t', file=g)

if missing_patho_count > 0:
    print(f"WARNING: {missing_patho_count} CNV(s) had no pathogenicity prediction; "
          f"assigned 'Uncertain significance' as default.", file=sys.stderr)

