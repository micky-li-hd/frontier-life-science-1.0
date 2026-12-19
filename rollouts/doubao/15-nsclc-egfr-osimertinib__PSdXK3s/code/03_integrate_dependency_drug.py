#!/usr/bin/env python3
import json
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore', category=FutureWarning)
BASE = Path('/app/data/depmap24q2')
PRISM = Path('/app/data/prism20q2')
OUT = Path('/app/analysis/integrated')
OUT.mkdir(parents=True, exist_ok=True)
EGFR = 'EGFR (1956)'

models = pd.read_csv(BASE / 'Model.csv')
profiles = pd.read_csv(BASE / 'OmicsProfiles.csv')
profiles = profiles[profiles.Datatype.isin(['wes', 'wgs'])]
profile_map = profiles.set_index('ProfileID').ModelID.to_dict()
maf = pd.read_csv(BASE / 'OmicsSomaticMutationsMAFProfile.maf', sep='\t',
                  usecols=['Tumor_Sample_Barcode', 'Hugo_Symbol', 'Variant_Classification',
                           'Variant_Type', 'Protein_Change'], low_memory=False)
egfr = maf[maf.Hugo_Symbol.eq('EGFR')].copy()
egfr['ModelID'] = egfr.Tumor_Sample_Barcode.map(profile_map)
egfr = egfr[egfr.ModelID.isin(set(models.ModelID))]
noncoding = {"5'Flank", "3'Flank", "5'UTR", "3'UTR", 'RNA', 'Intron', 'IGR'}
egfr_functional = egfr[~egfr.Variant_Classification.isin(noncoding)].copy()

def codon(change):
    match = re.search(r'p\.[A-Za-z*](\d+)', str(change))
    return int(match.group(1)) if match else np.nan

def annotate(group):
    changes = sorted(set(group.Protein_Change.dropna().astype(str)))
    ex19, l858r, t790m = [], [], []
    for row in group.itertuples():
        change = str(row.Protein_Change)
        position = codon(change)
        is_ex19 = ((row.Variant_Classification in {'In_Frame_Del', 'In_Frame_Ins'}
                    and np.isfinite(position) and 742 <= position <= 759)
                   or (row.Variant_Classification in {'In_Frame_Del', 'In_Frame_Ins'} and bool(re.search(r'p\.(E746|L747|R748|E749|A750)', change))))
        if is_ex19:
            ex19.append(change)
        elif change == 'p.L858R':
            l858r.append(change)
        elif change == 'p.T790M':
            t790m.append(change)
    genotype = 'exon19del' if ex19 else 'L858R' if l858r else 'other_EGFR' if changes else 'EGFR_WT'
    return pd.Series({'genotype': genotype, 'egfr_changes': ';'.join(changes),
                      'exon19_changes': ';'.join(sorted(set(ex19))),
                      'has_T790M': bool(t790m), 'n_egfr_changes': len(changes)})

annotation = egfr_functional.groupby('ModelID').apply(annotate, include_groups=False)
mutation_profiles = profiles.groupby('ModelID').size().rename('n_mutation_profiles')
models = models.merge(mutation_profiles, on='ModelID', how='left').merge(annotation, on='ModelID', how='left')
models['genotype'] = np.where(models.n_mutation_profiles.isna(), 'no_mutation_profile',
                             models.genotype.fillna('EGFR_WT'))
models['egfr_changes'] = models.egfr_changes.fillna('')
models['exon19_changes'] = models.exon19_changes.fillna('')
models['has_T790M'] = models.has_T790M.fillna(False)

def read_one_gene(path, gene=EGFR):
    header = pd.read_csv(path, nrows=0)
    first = header.columns[0]
    values = pd.read_csv(path, usecols=[first, gene])
    return values.rename(columns={first: 'ModelID', gene: Path(path).stem})

corrected = read_one_gene(BASE / 'CRISPRGeneEffect.csv')
uncorrected = read_one_gene(BASE / 'CRISPRGeneEffectUncorrected.csv')
cn = read_one_gene(BASE / 'OmicsAbsoluteCNGene.csv')
models = models.merge(corrected, on='ModelID', how='left')
models = models.merge(uncorrected, on='ModelID', how='left')
models = models.merge(cn.rename(columns={'OmicsAbsoluteCNGene': 'EGFR_absolute_CN'}), on='ModelID', how='left')

expr_path = BASE / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv'
expr_header = pd.read_csv(expr_path, nrows=0)
first = expr_header.columns[0]
expr = pd.read_csv(expr_path, usecols=[first, EGFR]).rename(columns={first: 'ModelID', EGFR: 'EGFR_log2_TPM_plus1'})
models = models.merge(expr, on='ModelID', how='left')
models.to_csv(OUT / 'all_models_egfr_annotations.csv', index=False)

COHORTS = {
    'strict_LUAD': models[models.OncotreeSubtype.eq('Lung Adenocarcinoma')].copy(),
    'NSCLC_primary': models[models.OncotreePrimaryDisease.eq('Non-Small Cell Lung Cancer')].copy(),
}

def compare(x, y, n_perm=20000, seed=1956):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x, y = x[np.isfinite(x)], y[np.isfinite(y)]
    result = {'n_mutant': len(x), 'n_WT': len(y),
              'mutant_median': float(np.median(x)) if len(x) else None,
              'WT_median': float(np.median(y)) if len(y) else None,
              'mutant_mean': float(np.mean(x)) if len(x) else None,
              'WT_mean': float(np.mean(y)) if len(y) else None}
    if len(x) < 2 or len(y) < 2:
        result['test'] = 'not performed: fewer than two observations in a group'
        return result
    observed = np.mean(x) - np.mean(y)
    welch = stats.ttest_ind(x, y, equal_var=False)
    mw = stats.mannwhitneyu(x, y, alternative='two-sided')
    rng = np.random.default_rng(seed)
    both = np.concatenate([x, y])
    extreme = 0
    bootstrap = []
    for i in range(n_perm):
        perm = rng.permutation(both)
        xb, yb = perm[:len(x)], perm[len(x):]
        diff = xb.mean() - yb.mean()
        extreme += abs(diff) >= abs(observed) - 1e-12
        if i < 10000:
            xx = rng.choice(x, len(x), replace=True)
            yy = rng.choice(y, len(y), replace=True)
            bootstrap.append(xx.mean() - yy.mean())
    result.update({
        'mean_difference_mutant_minus_WT': float(observed),
        'mean_difference_bootstrap95': [float(v) for v in np.quantile(bootstrap, [0.025, 0.975])],
        'welch_t': float(welch.statistic), 'welch_p': float(welch.pvalue),
        'mannwhitney_U': float(mw.statistic), 'mannwhitney_p': float(mw.pvalue),
        'permutation_p_mean_difference': float((extreme + 1) / (n_perm + 1)),
        'rank_biserial_for_lower_mutant_values': float(1 - 2 * mw.statistic / (len(x) * len(y))),
    })
    return result

results = {'source': 'DepMap 24Q2 Public; MAF/profile/Model/Chronos/uncorrected/absolute CN/expression',
           'cohorts': {}}
for cohort_name, cohort in COHORTS.items():
    entry = {'n_models': len(cohort), 'genotype_counts': cohort.genotype.value_counts().to_dict(),
             'outcomes': {}}
    for outcome in ['CRISPRGeneEffect', 'CRISPRGeneEffectUncorrected']:
        entry['outcomes'][outcome] = {}
        wt = cohort[(cohort.genotype == 'EGFR_WT') & cohort[outcome].notna()]
        wt_expressed = wt[wt.EGFR_log2_TPM_plus1 >= 1]
        for mutant in ['exon19del', 'L858R', 'other_EGFR', 'activating_ex19_or_L858R']:
            if mutant == 'activating_ex19_or_L858R':
                mg = cohort[cohort.genotype.isin(['exon19del', 'L858R'])]
            else:
                mg = cohort[cohort.genotype == mutant]
            entry['outcomes'][outcome][mutant + '_vs_WT'] = compare(mg[outcome], wt[outcome])
            entry['outcomes'][outcome][mutant + '_vs_EGFR_expressed_WT'] = compare(
                mg[outcome], wt_expressed[outcome])
        entry['WT_with_effect_n'] = len(wt)
        entry['WT_with_effect_and_TPM_ge1_n'] = len(wt_expressed)
        entry['WT_EGFR_expression_median_log2TPM1'] = float(wt.EGFR_log2_TPM_plus1.median())
    results['cohorts'][cohort_name] = entry

# PRISM eight-dose data. Only osimertinib columns are loaded; mechanism/target
# fields in the source metadata are deliberately not used.
treatment = pd.read_csv(PRISM / 'prism-repurposing-20q2-secondary-screen-replicate-collapsed-treatment-info.csv')
osim = treatment[treatment.name.str.lower().eq('osimertinib')].copy()
osim['dose'] = pd.to_numeric(osim.dose)
column_dose = osim.drop_duplicates('column_name').set_index('column_name').dose.to_dict()
column_screen = osim.drop_duplicates('column_name').set_index('column_name').screen_id.to_dict()
lfc_path = PRISM / 'prism-repurposing-20q2-secondary-screen-replicate-collapsed-logfold-change.csv'
header = pd.read_csv(lfc_path, nrows=0)
first = header.columns[0]
use = [first] + [c for c in header.columns if c in column_dose]
lfc = pd.read_csv(lfc_path, usecols=use).rename(columns={first: 'row_name'})
cell_info = pd.read_csv(PRISM / 'prism-repurposing-20q2-secondary-screen-cell-line-info.csv')
cell_info = cell_info[cell_info.passed_str_profiling.astype(str).str.upper().eq('TRUE')]
row_map = cell_info.set_index('row_name').depmap_id.to_dict()
long = lfc.melt(id_vars='row_name', var_name='column_name', value_name='LFC')
long['ModelID'] = long.row_name.map(row_map)
long = long[long.ModelID.notna()].copy()
long['dose_uM'] = long.column_name.map(column_dose)
long['screen_id'] = long.column_name.map(column_screen)
long = long[np.isfinite(long.LFC)]
long = long.merge(models[['ModelID', 'CellLineName', 'OncotreeSubtype', 'OncotreePrimaryDisease',
                          'genotype', 'egfr_changes', 'has_T790M', 'EGFR_log2_TPM_plus1',
                          'CRISPRGeneEffect', 'CRISPRGeneEffectUncorrected']], on='ModelID', how='left')
long.to_csv(OUT / 'osimertinib_prism_long.csv', index=False)

def response_summaries(group):
    rows = []
    for (model_id, screen), frame in group.groupby(['ModelID', 'screen_id']):
        frame = frame.dropna(subset=['dose_uM', 'LFC']).sort_values('dose_uM')
        if len(frame) < 4:
            continue
        logdose = np.log10(frame.dose_uM.to_numpy())
        y = frame.LFC.to_numpy()
        span = logdose.max() - logdose.min()
        auc = np.trapezoid(y, logdose) / span if span > 0 else np.nan
        low = frame[frame.dose_uM <= 0.625]
        rows.append({'ModelID': model_id, 'screen_id': screen, 'response_auc_LFC': auc,
                     'mean_LFC_low_doses_le_0.625': low.LFC.mean(),
                     'LFC_highest_dose': frame.iloc[-1].LFC,
                     'n_doses': len(frame)})
    return pd.DataFrame(rows)

response = response_summaries(long)
response = response.merge(models[['ModelID', 'CellLineName', 'OncotreeSubtype', 'OncotreePrimaryDisease',
                                 'genotype', 'egfr_changes', 'has_T790M', 'EGFR_log2_TPM_plus1',
                                 'CRISPRGeneEffect', 'CRISPRGeneEffectUncorrected']], on='ModelID', how='left')
response.to_csv(OUT / 'osimertinib_response_by_model.csv', index=False)

results['prism'] = {'source': 'PRISM Repurposing 20Q2 secondary screen; replicate-collapsed ComBat-corrected LFC',
                    'identity': {'broad_id': 'BRD-K42805893-001-04-9',
                                 'source_smiles': osim.smiles.dropna().iloc[0]},
                    'doses_by_screen': {s: sorted(g.dose_uM.unique().tolist()) for s, g in long.groupby('screen_id')},
                    'n_model_screen_rows': int(len(response)),
                    'screens': {}}
for screen in ['MTS010', 'HTS002']:
    screen_response = response[response.screen_id.eq(screen)]
    screen_entry = {'n_models': int(screen_response.ModelID.nunique()), 'cohorts': {}}
    for cohort_name, cohort_ids in [('strict_LUAD', set(COHORTS['strict_LUAD'].ModelID)),
                                    ('NSCLC_primary', set(COHORTS['NSCLC_primary'].ModelID))]:
        cohort = screen_response[screen_response.ModelID.isin(cohort_ids)]
        genotype_counts = cohort.groupby('genotype').ModelID.nunique().to_dict()
        outcome_entry = {'n_model_screen_rows_by_genotype': genotype_counts, 'comparisons': {}}
        wt = cohort[cohort.genotype.eq('EGFR_WT')]
        for outcome in ['response_auc_LFC', 'mean_LFC_low_doses_le_0.625', 'LFC_highest_dose']:
            outcome_entry[outcome] = {}
            for mutant in ['exon19del', 'L858R', 'other_EGFR', 'activating_ex19_or_L858R']:
                if mutant == 'activating_ex19_or_L858R':
                    mg = cohort[cohort.genotype.isin(['exon19del', 'L858R'])]
                else:
                    mg = cohort[cohort.genotype.eq(mutant)]
                outcome_entry[outcome][mutant + '_vs_WT'] = compare(mg[outcome], wt[outcome])
        dose_rows = []
        for dose, dose_frame in long[(long.screen_id == screen) & long.ModelID.isin(cohort_ids)].groupby('dose_uM'):
            dose_entry = {'dose_uM': float(dose)}
            for genotype in ['exon19del', 'L858R', 'EGFR_WT']:
                values = dose_frame[dose_frame.genotype == genotype].LFC
                dose_entry[genotype + '_n'] = int(values.notna().sum())
                dose_entry[genotype + '_mean_LFC'] = float(values.mean()) if len(values) else None
                dose_entry[genotype + '_sem_LFC'] = float(values.sem()) if len(values) > 1 else None
            dose_rows.append(dose_entry)
        outcome_entry['dose_response_means'] = dose_rows
        correlated = cohort[np.isfinite(cohort.response_auc_LFC) & np.isfinite(cohort.CRISPRGeneEffect)]
        if len(correlated) >= 5:
            rho = stats.spearmanr(correlated.CRISPRGeneEffect, correlated.response_auc_LFC)
            outcome_entry['spearman_EGFR_CRISPR_vs_drug_AUC'] = {
                'n': len(correlated), 'rho': float(rho.statistic), 'p': float(rho.pvalue)}
        screen_entry['cohorts'][cohort_name] = outcome_entry
    results['prism']['screens'][screen] = screen_entry

with open(OUT / 'integrated_results.json', 'w') as handle:
    json.dump(results, handle, indent=2)

print('GENOTYPE COUNTS')
for name, cohort in COHORTS.items():
    print(name, cohort.genotype.value_counts().to_dict())
print('\nCRISPR KEY RESULTS')
for cohort_name, cohort_result in results['cohorts'].items():
    for outcome in ['CRISPRGeneEffect', 'CRISPRGeneEffectUncorrected']:
        for mutant in ['exon19del_vs_WT', 'L858R_vs_WT', 'activating_ex19_or_L858R_vs_WT']:
            r = cohort_result['outcomes'][outcome][mutant]
            print(cohort_name, outcome, mutant, json.dumps(r))
print('\nPRISM KEY RESULTS')
for screen, screen_result in results['prism']['screens'].items():
    for cohort_name, cohort_result in screen_result['cohorts'].items():
        print(screen, cohort_name, 'counts', cohort_result['n_model_screen_rows_by_genotype'])
        for outcome in ['response_auc_LFC', 'mean_LFC_low_doses_le_0.625']:
            for mutant in ['exon19del_vs_WT', 'L858R_vs_WT', 'activating_ex19_or_L858R_vs_WT']:
                print(screen, cohort_name, outcome, mutant,
                      json.dumps(cohort_result[outcome][mutant]))
        print('correlation', cohort_result.get('spearman_EGFR_CRISPR_vs_drug_AUC'))
print('\nMODELS WITH DRUG RESPONSE')
print(response[response.genotype.isin(['exon19del', 'L858R'])][['screen_id', 'ModelID', 'CellLineName', 'genotype',
      'response_auc_LFC', 'mean_LFC_low_doses_le_0.625', 'CRISPRGeneEffect',
      'CRISPRGeneEffectUncorrected', 'egfr_changes']].sort_values(['screen_id', 'genotype', 'response_auc_LFC']).to_string(index=False))
