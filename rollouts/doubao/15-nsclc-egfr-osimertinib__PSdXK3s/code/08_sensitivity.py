#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path('/app')
OUT = ROOT / 'analysis/sensitivity'
OUT.mkdir(parents=True, exist_ok=True)

ann = pd.read_csv(ROOT / 'analysis/integrated/all_models_egfr_annotations.csv', low_memory=False)
rna = pd.read_csv(ROOT / 'analysis/rnai/rnai_egfr_dependency.csv')
sanger = pd.read_csv(ROOT / 'analysis/sanger/sanger_egfr_fitness_merged.csv')
gdsc = pd.read_csv(ROOT / 'analysis/gdsc/gdsc_response_by_model.csv')
prism = pd.read_csv(ROOT / 'analysis/integrated/osimertinib_response_by_model.csv')
prism24 = pd.read_csv(ROOT / 'analysis/integrated/prism24q2_osimertinib_2.5uM.csv')


def cohort(frame, name):
    if name == 'strict_LUAD':
        return frame[frame.OncotreeSubtype.eq('Lung Adenocarcinoma')]
    if name == 'NSCLC_primary':
        return frame[frame.OncotreePrimaryDisease.eq('Non-Small Cell Lung Cancer')]
    raise ValueError(name)


def permutation_p(x, y, iterations=50000, seed=1956):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    observed = x.mean() - y.mean()
    pooled = np.concatenate([x, y])
    rng = np.random.default_rng(seed)
    extreme = 0
    for _ in range(iterations):
        rng.shuffle(pooled)
        extreme += abs(pooled[:len(x)].mean() - pooled[len(x):].mean()) >= abs(observed) - 1e-12
    return float((extreme + 1) / (iterations + 1))


def comparison(mutant, wt, do_permutation=True):
    x = mutant.value.to_numpy(float)
    y = wt.value.to_numpy(float)
    result = {
        'n_mutant': int(len(x)), 'n_WT': int(len(y)),
        'mutant_mean': float(x.mean()), 'WT_mean': float(y.mean()),
        'mutant_median': float(np.median(x)), 'WT_median': float(np.median(y)),
        'mean_difference_mutant_minus_WT': float(x.mean() - y.mean()),
    }
    if len(x) >= 2 and len(y) >= 2:
        welch = stats.ttest_ind(x, y, equal_var=False)
        mann = stats.mannwhitneyu(x, y, alternative='two-sided')
        result.update({'welch_p': float(welch.pvalue), 'mannwhitney_p': float(mann.pvalue)})
        if do_permutation:
            result['permutation_p_mean_difference'] = permutation_p(x, y)
    else:
        result['test'] = 'not performed: fewer than two observations in a group'
    return result


def frame_for(source, cohort_name, value_column, screen=None):
    if source == 'DepMap':
        frame = ann
    elif source == 'DEMETER2':
        frame = rna
    elif source == 'Sanger':
        frame = sanger[(sanger.source == 'Sanger') &
                       (sanger.qc_pass.astype(str).str.upper() == 'TRUE')]
    elif source == 'GDSC2':
        frame = gdsc
    elif source == 'PRISM20Q2':
        frame = prism[prism.screen_id == screen]
    elif source == 'PRISM24Q2':
        frame = prism24
    else:
        raise ValueError(source)
    if 'OncotreeSubtype' not in frame.columns:
        frame = frame.merge(ann[['ModelID', 'OncotreeSubtype', 'OncotreePrimaryDisease']],
                            on='ModelID', how='left')
    frame = cohort(frame, cohort_name)
    columns = ['ModelID', 'CellLineName', 'genotype', value_column]
    if source == 'Sanger':
        frame = frame.rename(columns={'EGFR_fitness_fold_change': value_column})
    return frame[columns].rename(columns={value_column: 'value'}).dropna(subset=['value'])


specs = []
for outcome, label in [('CRISPRGeneEffect', 'corrected_CRISPR'),
                       ('CRISPRGeneEffectUncorrected', 'uncorrected_CRISPR')]:
    for genotype in ['exon19del', 'L858R', 'activating']:
        specs.append(('DepMap', 'strict_LUAD', outcome, None, genotype, label))
for genotype in ['exon19del', 'L858R', 'activating']:
    specs.append(('DEMETER2', 'strict_LUAD', 'EGFR_RNAi_dependency', None, genotype, 'RNAi'))
    specs.append(('Sanger', 'strict_LUAD', 'EGFR_fitness_fold_change', None, genotype, 'Sanger_CRISPR'))
    specs.append(('GDSC2', 'strict_LUAD', 'viability_auc', None, genotype, 'GDSC2_viability_AUC'))
for screen in ['MTS010', 'HTS002']:
    for genotype in ['exon19del', 'L858R', 'activating']:
        specs.append(('PRISM20Q2', 'strict_LUAD', 'response_auc_LFC', screen, genotype,
                      f'PRISM_{screen}_AUC'))
for genotype in ['exon19del', 'L858R', 'activating']:
    specs.append(('PRISM24Q2', 'strict_LUAD', 'LFC_2.5uM', None, genotype,
                  'PRISM24Q2_2.5uM_LFC'))

results = {'permutation_iterations': 50000, 'comparisons': {}, 'leave_one_mutant_out': {}}
for source, cohort_name, outcome, screen, genotype, label in specs:
    key = f'{label}_{genotype}'
    frame = frame_for(source, cohort_name, outcome, screen)
    wt = frame[frame.genotype == 'EGFR_WT']
    if genotype == 'activating':
        mutant = frame[frame.genotype.isin(['exon19del', 'L858R'])]
    else:
        mutant = frame[frame.genotype == genotype]
    results['comparisons'][key] = comparison(mutant, wt)
    if genotype == 'activating' and len(mutant) >= 3:
        influences = []
        for omitted in mutant.itertuples():
            reduced = mutant[mutant.ModelID != omitted.ModelID]
            entry = {
                'omitted_ModelID': omitted.ModelID,
                'omitted_CellLineName': omitted.CellLineName,
                'omitted_genotype': omitted.genotype,
                'omitted_value': float(omitted.value),
                **comparison(reduced, wt, do_permutation=False),
            }
            influences.append(entry)
        results['leave_one_mutant_out'][key] = influences

family = ['corrected_CRISPR_activating', 'RNAi_activating', 'Sanger_CRISPR_activating',
          'GDSC2_viability_AUC_activating', 'PRISM_MTS010_AUC_activating',
          'PRISM_HTS002_AUC_activating', 'PRISM24Q2_2.5uM_LFC_activating']
pvalues = [results['comparisons'][key]['mannwhitney_p'] for key in family]
qvalues = multipletests(pvalues, method='fdr_bh')[1]
results['BH_FDR_across_seven_strict_LUAD_activating_MW_tests'] = dict(zip(family, qvalues.tolist()))

regression_data = ann[ann.OncotreeSubtype.eq('Lung Adenocarcinoma') &
                      ann.genotype.isin(['EGFR_WT', 'exon19del', 'L858R'])].copy()
regression_data['activating'] = regression_data.genotype.isin(['exon19del', 'L858R']).astype(int)
regression_data['log2_absolute_CN_plus1'] = np.log2(regression_data.EGFR_absolute_CN + 1)
regression_data['EGFR_expression'] = regression_data.EGFR_log2_TPM_plus1
results['depmap_adjusted_regressions'] = {}
for outcome in ['CRISPRGeneEffect', 'CRISPRGeneEffectUncorrected']:
    for covariates in [['log2_absolute_CN_plus1'],
                       ['log2_absolute_CN_plus1', 'EGFR_expression']]:
        columns = [outcome, 'activating'] + covariates
        data = regression_data[columns].dropna()
        design = sm.add_constant(data[['activating'] + covariates])
        fit = sm.OLS(data[outcome], design).fit(cov_type='HC3')
        results['depmap_adjusted_regressions'][f'{outcome}__{"+".join(covariates)}'] = {
            'n': int(fit.nobs), 'n_activating': int(data.activating.sum()),
            'activating_coefficient': float(fit.params.activating),
            'activating_HC3_p': float(fit.pvalues.activating),
            'activating_CI95': [float(x) for x in fit.conf_int().loc['activating']],
            'covariates': covariates,
        }

with open(OUT / 'sensitivity_results.json', 'w') as handle:
    json.dump(results, handle, indent=2)

rows = []
for key, entries in results['leave_one_mutant_out'].items():
    for entry in entries:
        rows.append({'analysis': key, **entry})
pd.DataFrame(rows).to_csv(OUT / 'leave_one_mutant_out.csv', index=False)

print('STRICT LUAD ACTIVATING vs WT')
for key in family:
    result = results['comparisons'][key]
    print(key, json.dumps(result), 'BH_q=',
          results['BH_FDR_across_seven_strict_LUAD_activating_MW_tests'][key])
print('\nLEAVE ONE OUT')
for key, entries in results['leave_one_mutant_out'].items():
    print(key)
    for entry in entries:
        print(' omit', entry['omitted_CellLineName'], 'diff',
              round(entry['mean_difference_mutant_minus_WT'], 4), 'MW p',
              entry.get('mannwhitney_p'))
print('\nADJUSTED CRISPR REGRESSIONS')
for key, result in results['depmap_adjusted_regressions'].items():
    print(key, json.dumps(result))
