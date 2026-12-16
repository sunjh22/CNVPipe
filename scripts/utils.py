#!/usr/bin/env python3

# Includes all functions used in CNVPipe
import os
import subprocess
from collections import defaultdict
import pandas as pd

def testSameCNVType(cn1, cn2):
    """Test if two CNVs are the same type"""
    return (cn1 > 2 and cn2 > 2) or (cn1 < 2 and cn2 < 2)


def readCNVFile(infile, tool):
    """Read file content of different sources into a CNV list"""
    cnvList = []
    with open(infile) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('chrom'):
                continue
            x = line.split('\t')
            if tool == 'CNVKit':
                chrom, start, end, cn = x[0], int(x[1]), int(x[2]), int(x[5])
            elif tool in ['MOPS', 'merge']:
                chrom, start, end, cn = x[0], int(x[1]), int(x[2]), int(x[3])
            elif tool in ['Smoove', 'Delly']:
                # Skip human alt/random/unplaced contigs (e.g. chr1_KI270706v1_random, chrUn_...)
                # without dropping non-human chromosomes like NC_029256.1 or scaffold_1.
                if x[0].startswith('chr') and '_' in x[0]:
                    continue
                chrom, start, end, cn = x[0], int(x[1]), int(x[2]), int(x[3])
            elif tool in ['Bad', 'Normal']:
                chrom, start, end, cn = x[0], int(x[1]), int(x[2]), 0
            else:
                raise ValueError('No tool is indicated, please indicate one!')
            if cn == 2:
                continue
            cnvList.append([chrom, start, end, cn])

    return cnvList


def testOverlapped(cnv1, cnv2):
    """ Test whether two CNVs are overlapped
    >>> testOverlapped(['chr1',1,10], ['chr1',10,20])
    False

    >>> testOverlapped(['chr1',5,15], ['chr1',10,20])
    True

    >>> testOverlapped(['chr1',12,20], ['chr1',10,20])
    True

    >>> testOverlapped(['chr1',15,25], ['chr1',10,20])
    True

    >>> testOverlapped(['chr1',20,30], ['chr1',10,20])
    False

    >>> testOverlapped(['chr1',8,25], ['chr1',10,20])
    True

    >>> testOverlapped(['chr1',10,20], ['chr1',10,20])
    True

    >>> testOverlapped(['chr1',10,25], ['chr1',10,20])
    True

    >>> testOverlapped(['chr2',10,20], ['chr1',10,20])
    False
    """
    c1, s1, e1 = cnv1[0], int(cnv1[1]), int(cnv1[2])
    c2, s2, e2 = cnv2[0], int(cnv2[1]), int(cnv2[2])
    cnvLen1, cnvLen2 = e1 - s1, e2 - s2
    assert cnvLen1 > 0 and cnvLen2 > 0, "The length of CNV is less than 0, please check your input CNVs."
    if c1 == c2 and s1 < e2 and s2 < e1:
        return True

    return False


def calculateOverlapProp(cnv1, cnv2):
    """ Calculate the overlapped proportion between two CNVs
    >>> calculateOverlapProp(['chr1',100,1000,1], ['chr1',500,1000,0])
    (500, 0.56, 1.0)
    """
    c1, s1, e1, cn1 = cnv1[0], int(cnv1[1]), int(cnv1[2]), int(cnv1[3])
    c2, s2, e2, cn2 = cnv2[0], int(cnv2[1]), int(cnv2[2]), int(cnv2[3])
    cnvLen1, cnvLen2 = e1 - s1, e2 - s2
    overlap = 0
    assert cnvLen1 > 0 and cnvLen2 > 0, "The length of CNV is less than 0, please check input CNVs"
    if c1 == c2 and testSameCNVType(cn1, cn2):
        overlap = max(0, min(e1, e2) - max(s1, s2))

    prop1 = round((overlap / cnvLen1), 2)
    prop2 = round((overlap / cnvLen2), 2)
    return overlap, prop1, prop2


def calculateOverlapProp4Region(cnv1, cnv2):
    """ Calculate the overlapped proportion between CNV and genomic region
    >>> calculateOverlapProp4Region(['chr1',100,1000], ['chr1',500,1000])
    (500, 0.56, 1.0)
    """
    c1, s1, e1 = cnv1[0], int(cnv1[1]), int(cnv1[2])
    c2, s2, e2 = cnv2[0], int(cnv2[1]), int(cnv2[2])
    cnvLen1, cnvLen2 = e1 - s1, e2 - s2
    overlap = 0
    assert cnvLen1 > 0 and cnvLen2 > 0, "The length of CNV is less than 0, please check input CNVs"
    if c1 == c2:
        overlap = max(0, min(e1, e2) - max(s1, s2))

    prop1 = round((overlap / cnvLen1), 2)
    prop2 = round((overlap / cnvLen2), 2)
    return overlap, prop1, prop2


def mergeConsecutiveSegments(cnvList, shift=0):
    """ Merge consecutive segments and average copy number
    >>> mergeConsecutiveSegments([['chr1',1,10,1], ['chr1',10,20,0], ['chr2',1,5,3], ['chr2',5,10,4], ['chr2',10,20,1], ['chr3',1,10,4], ['chr3',10,20,8]], shift=0)
    [['chr1', 1, 20, 0], ['chr2', 1, 10, 4], ['chr2', 10, 20, 1], ['chr3', 1, 20, 6]]

    >>> mergeConsecutiveSegments([['chr1',1,10,1], ['chr1',11,20,0], ['chr2',1,5,3], ['chr2',6,10,4], ['chr2',11,20,1], ['chr3',1,10,4], ['chr3',11,20,8]], shift=1)
    [['chr1', 1, 20, 0], ['chr2', 1, 10, 4], ['chr2', 11, 20, 1], ['chr3', 1, 20, 6]]
    """
    new_cnvList = []
    # in some cases, no CNVs could be detected, we need to allow the input to be blank
    if len(cnvList) == 0:
        new_cnvList.append(['chrom', 'start', 'end', 'cn'])
        return new_cnvList
    tmpChrom, tmpStart, tmpEnd, tmpCN = cnvList[0]
    for i in range(1, len(cnvList)):
        chrom, start, end, cn = cnvList[i]
        if chrom == tmpChrom and testSameCNVType(tmpCN, cn) and start == tmpEnd + shift:
            tmpEnd = end
            tmpCN = round((tmpCN + cn) / 2)
        else:
            new_cnvList.append([tmpChrom, tmpStart, tmpEnd, tmpCN])
            tmpChrom, tmpStart, tmpEnd, tmpCN = chrom, start, end, cn

    new_cnvList.append([tmpChrom, tmpStart, tmpEnd, tmpCN])
    return new_cnvList


def resolveConflictCNVs(cnvList):
    """ Find and remove conflicted CNVs
    >>> resolveConflictCNVs([['chr1',100,1000,1], ['chr1',500,1200,3], ['chr1',800,2000,4], ['chr2',100,1000,3], ['chr3',100,1000,1], ['chr3',1000,2000,4], ['chr3',1500,2500,4]])
    [['chr2', 100, 1000, 3], ['chr3', 100, 1000, 1]]
    """
    # Deduplicate exact identical entries first, preserving order
    unique_cnvs = []
    seen = set()
    for x in cnvList:
        key = (x[0], int(x[1]), int(x[2]), int(x[3]))
        if key not in seen:
            seen.add(key)
            unique_cnvs.append(x)

    # Group by chromosome for faster conflict checks
    by_chrom = defaultdict(list)
    for idx, x in enumerate(unique_cnvs):
        by_chrom[x[0]].append((idx, x))

    new_cnvList = []
    for idx, x in enumerate(unique_cnvs):
        cnvLen = int(x[2]) - int(x[1])
        if cnvLen < 100:
            continue
        has_conflict = False
        for jdx, y in by_chrom[x[0]]:
            if idx != jdx and testOverlapped(x[:3], y[:3]):
                has_conflict = True
                break
        if not has_conflict:
            new_cnvList.append(x)

    return new_cnvList


def mergeCNVFromTools(cnvList, min_threshold=0.75, max_threshold=0.95):
    """ Merge CNV result from different tools
    >>> mergeCNVFromTools([['chr1',0,1000,1,'smoove'], ['chr1',2000,4000,3,'smoove'], ['chr1',5000,6000,4,'smoove'], \
                           ['chr1',100,1000,0,'delly'], ['chr1',5500,6500,4,'delly'], ['chr2',0,1000,1,'delly'], \
                           ['chr1',200,1100,1,'cnvkit'], ['chr1',5100,6000,4,'cnvkit'], ['chr2',100,1100,1,'cnvkit'], \
                           ['chr1',200,1200,1,'cnvpytor'], ['chr1',5500,6400,4,'cnvpytor'], ['chr3',0,1100,1,'cnvpytor'], \
                           ['chr1',1000,1100,1,'mops'], ['chr1',5300,6300,4,'mops'], ['chr4',0,1000,1,'mops']])
    [['chr1', 0, 1200, 1, 'smoove,delly,cnvkit,cnvpytor,mops', 5, 225.0], ['chr1', 2000, 4000, 3, 'smoove', 1, 0.0], ['chr1', 5000, 6000, 4, 'smoove,cnvkit', 2, 90.0], ['chr1', 5300, 6500, 4, 'delly,cnvpytor,mops', 3, 141.7], ['chr2', 0, 1100, 1, 'delly,cnvkit', 2, 81.8], ['chr3', 0, 1100, 1, 'cnvpytor', 1, 0.0], ['chr4', 0, 1000, 1, 'mops', 1, 0.0]]
    """
    # Group deep-copied entries by chromosome preserving first-appearance order
    by_chrom = {}
    for item in cnvList:
        chrom = item[0]
        if chrom not in by_chrom:
            by_chrom[chrom] = []
        by_chrom[chrom].append(list(item))

    mergedCnvs = []
    for chrom_cnvs in by_chrom.values():
        while chrom_cnvs:
            cnv1 = chrom_cnvs.pop(0)
            remaining = []
            accumLen = 0
            tmpCN = [cnv1[3]]
            for cnv2 in chrom_cnvs:
                # if overlap proportion is larger than the threshold, extend breakpoints
                overlap, prop1, prop2 = calculateOverlapProp(cnv1[:4], cnv2[:4])
                if min(prop1, prop2) > min_threshold or max(prop1, prop2) > max_threshold:
                    cnv1[1:3] = [min(cnv1[1], cnv2[1]), max(cnv1[2], cnv2[2])]
                    cnv1[-1] = ','.join([cnv1[-1], cnv2[-1]])
                    accumLen += overlap
                    tmpCN.append(cnv2[3])
                else:
                    remaining.append(cnv2)

            # Deduplicate tools while preserving deterministic tool priority order
            tools = list(dict.fromkeys(cnv1[-1].split(',')))
            cnv1[-1] = ",".join(tools)
            cnv1.append(len(tools))
            cnv1[3] = max(tmpCN, key=tmpCN.count)
            accumFold = round(accumLen * 100 / (int(cnv1[2]) - int(cnv1[1])), 1)   # percentage
            cnv1.append(accumFold)
            mergedCnvs.append(cnv1)
            chrom_cnvs = remaining

    return mergedCnvs


def readCNV2DataFrame(infile, recurrent=False):
    """Read output from CNVPipe, convert into a DataFrame"""
    if not recurrent:
        cnv_df = pd.read_csv(infile, sep='\t', usecols=[0, 1, 2, 3])
        cnv_df.columns = ['chrom', 'start', 'end', 'cn']
    else:
        cnv_df = pd.read_csv(infile, sep='\t', usecols=[0, 1, 2, 3, 4])
        cnv_df.columns = ['chrom', 'start', 'end', 'cn', 'samples']
    if cnv_df.empty:
        cnv_df.insert(3, 'cnv', [])
        return cnv_df.drop('cn', axis=1)
    cnv_df['chrom'] = cnv_df['chrom'].astype(str)
    cnv_df['start'] = cnv_df['start'].astype(int)
    cnv_df['end'] = cnv_df['end'].astype(int)
    cnv_df['cn'] = cnv_df['cn'].astype(int)
    if recurrent:
        cnv_df['samples'] = cnv_df['samples'].astype(str)
    cnv = ['DUP' if cn_value > 2 else 'DEL' for cn_value in cnv_df['cn']]
    cnv_df.insert(3, 'cnv', cnv)
    return (cnv_df.iloc[:10].drop('cn', axis=1) if not recurrent else cnv_df.drop('cn', axis=1))


def samplotPlot(cnvs, smp_name, control, recurrent=False, out_dir=None, dpi=200):
    """Use samplot to plot reads distribution for CNVs"""
    chrom, start, end, cnv = str(cnvs[0]), int(cnvs[1]), int(cnvs[2]), str(cnvs[3])
    size = end - start
    plot_start = max(1, start - round(size / 10))
    plot_end = end + round(size / 10)
    names = list(smp_name)
    bamFiles = [f'mapped/{sample}.bam' for sample in smp_name]
    if control:
        names.append(control)
        bamFiles.append(f'mapped/{control}.bam')
    if out_dir is None:
        tgt_dir = 'res/report/' + smp_name[0] if not recurrent else 'res/report/recurrentCNVs'
    else:
        tgt_dir = out_dir
    os.makedirs(tgt_dir, exist_ok=True)
    outFile = os.path.join(tgt_dir, f'{chrom}_{start}_{end}_{cnv}.png')
    width = max(6, len(names) * 3)
    height = max(3, min(8, len(names) * 2))
    subprocess.run(['samplot', 'plot',
                    '-n', *names,
                    '-b', *bamFiles,
                    '-c', chrom,
                    '-s', str(plot_start),
                    '-e', str(plot_end),
                    '-t', cnv,
                    '-w', '300',
                    '--same_yaxis_scales',
                    '--max_coverage_points', '1000',
                    '--coverage_tracktype', 'superimpose',
                    '--coverage-only',
                    '--legend_fontsize', '8',
                    '--marker_size', '2',
                    '--dpi', str(dpi),
                    '-H', str(height),
                    '-W', str(width),
                    '-o', outFile], check=True)


if __name__ == '__main__':

    import doctest
    failures, _ = doctest.testmod()
    if failures:
        raise SystemExit(1)
