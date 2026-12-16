#!/usr/bin/env python3

# Give overall score for each CNV based on previous metrics

import pandas as pd
import kmeans1d

inputFile = snakemake.input[0]
outputFile = snakemake.output[0]

OUTPUT_COLS = [
    'chrom', 'start', 'end', 'cn', 'cnv', 'toolNum',
    'pathogenicity', 'dosageGene', 'overall_score', 'priority',
]

cnvList = pd.read_csv(inputFile, sep='\t')

if cnvList.empty:
    pd.DataFrame(columns=OUTPUT_COLS).to_csv(outputFile, sep='\t', index=False)
else:
    # assign a score based on the predicted pathogenicity of CNV
    patho_score = {
        'Pathogenic': 1.0,
        'Likely pathogenic': 0.8,
        'Uncertain significance': 0.6,
        'Likely benign': 0.4,
        'Benign': 0.2,
    }
    cnvList['patho_score'] = [patho_score.get(str(x), 0.6) for x in cnvList['pathogenicity']]

    # a large dosage score will be assigned if there is a dosage gene in the CNV
    cnvList['dosage_score'] = [
        1 if (pd.notnull(x) and str(x).strip() not in ('', '0.0', '.', 'NA', 'None')) else 0
        for x in cnvList['dosageGene']
    ]

    # scale the five numeric support/quality features; fill constant (0-variance) columns with 1.0
    cnvList_part = cnvList.loc[:, ['toolNum', 'AS', 'DS', 'GS', 'MS']].astype(float)
    denom = cnvList_part.max() - cnvList_part.min()
    cnvList_part_scale = ((cnvList_part - cnvList_part.min()) / denom).fillna(1.0)
    cnvList_part_scale = cnvList_part_scale.rename(columns={
        'toolNum': 'toolNum_scale',
        'AS': 'AS_scale',
        'DS': 'DS_scale',
        'GS': 'GS_scale',
        'MS': 'MS_scale',
    })

    # construct a new dataframe with scaled features
    new_cnvList = pd.concat([cnvList, cnvList_part_scale], axis=1)

    # calculate overall score, 'patho_score' has large weight
    overall_score = (
        new_cnvList['toolNum_scale']
        + new_cnvList['AS_scale']
        + new_cnvList['DS_scale']
        + new_cnvList['GS_scale']
        + new_cnvList['patho_score'] * 7
        + new_cnvList['dosage_score']
        + new_cnvList['MS_scale']
    )

    # use one-dimensional clustering to separate CNVs into up to five categories
    scores_list = [float(v) for v in overall_score]
    k = min(5, len(scores_list))
    clusters, _centroids = kmeans1d.cluster(scores_list, k)

    # assign a star label for each cluster (1..5 stars)
    priority_label = ['*' * (min(int(c), 4) + 1) for c in clusters]
    new_cnvList = new_cnvList.assign(overall_score=overall_score.round(3), priority=priority_label)
    new_cnvList.sort_values(by='overall_score', axis=0, ascending=False, inplace=True)
    new_cnvList.loc[:, OUTPUT_COLS].to_csv(outputFile, sep='\t', index=False)

