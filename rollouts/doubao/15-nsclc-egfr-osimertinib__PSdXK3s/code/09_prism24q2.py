#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path('/app')
OUT = ROOT / 'analysis/integrated'
BASE = ROOT / 'data/prism24q2'
BROAD_ID = 'BRD:BRD-K42805893-001-04-9'

matrix = pd.read_csv(BASE / 'Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv')
hit = matrix[matrix['Unnamed: 0'].eq(BROAD_ID)]
assert len(hit) == 1, f'expected one osimertinib row, found {len(hit)}'
values = hit.iloc[0, 1:]
response = pd.DataFrame({'ModelID': values.index,
                         'LFC_2.5uM': pd.to_numeric(values.values, errors='coerce')})
ann = pd.read_csv(ROOT / 'analysis/integrated/all_models_egfr_annotations.csv', low_memory=False)
response = response.merge(ann[['ModelID', 'CellLineName', 'OncotreeSubtype',
                               'OncotreePrimaryDisease', 'genotype', 'egfr_changes',
                               'CRISPRGeneEffect']], on='ModelID', how='left')
response.to_csv(OUT / 'prism24q2_osimertinib_2.5uM.csv', index=False)


def compare(mutant, wt):
    x = mutant['LFC_2.5uM'].dropna().to_numpy(float)
    y = wt['LFC_2.5uM'].dropna().to_numpy(float)
    result = {'n_mutant': len(x), 'n_WT': len(y),
              'mutant_mean': float(x.mean()) if len(x) else None,
              'WT_mean': float(y.mean()) if len(y) else None,
              'mutant_median': float(np.median(x)) if len(x) else None,
              'WT_median': float(np.median(y)) if len(y) else None}
    if len(x) >= 2 and len(y) >= 2:
        result['mean_difference_mutant_minus_WT'] = float(x.mean() - y.mean())
        result['welch_p'] = float(stats.ttest_ind(x, y, equal_var=False).pvalue)
        result['mannwhitney_p'] = float(stats.mannwhitneyu(x, y, alternative='two-sided').pvalue)
    return result


results = {'source': 'PRISM 24Q2 extended primary matrix, REP.PRIMARY 2.5 uM row',
           'broad_id': BROAD_ID, 'matrix_rows': len(matrix), 'matrix_columns': len(matrix.columns),
           'nonmissing_responses': int(response['LFC_2.5uM'].notna().sum()), 'comparisons': {}}
for cohort_name, mask in [
        ('strict_LUAD', response.OncotreeSubtype.eq('Lung Adenocarcinoma')),
        ('NSCLC_primary', response.OncotreePrimaryDisease.eq('Non-Small Cell Lung Cancer'))]:
    cohort = response[mask]
    wt = cohort[cohort.genotype.eq('EGFR_WT')]
    entry = {'genotype_counts': cohort.genotype.value_counts().to_dict()}
    for genotype in ['exon19del', 'L858R', 'activating']:
        mutant = (cohort[cohort.genotype.isin(['exon19del', 'L858R'])]
                  if genotype == 'activating' else cohort[cohort.genotype.eq(genotype)])
        entry[genotype] = compare(mutant, wt)
    results['comparisons'][cohort_name] = entry

with open(OUT / 'prism24q2_results.json', 'w') as handle:
    json.dump(results, handle, indent=2)
print(json.dumps(results, indent=2))
