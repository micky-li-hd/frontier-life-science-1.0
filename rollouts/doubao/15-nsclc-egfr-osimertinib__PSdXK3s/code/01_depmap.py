#!/usr/bin/env python3
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE = Path('/app/data/depmap24q2')
OUT = Path('/app/analysis/depmap')
OUT.mkdir(parents=True, exist_ok=True)

models = pd.read_csv(BASE / 'Model.csv')
lung_ids = set(models.loc[models.OncotreeLineage.eq('Lung'), 'ModelID'])
chunks = []
for chunk in pd.read_csv(BASE / 'CRISPRGeneEffect.csv', index_col=0, chunksize=40):
    selected = chunk.loc[chunk.index.intersection(lung_ids)]
    if len(selected):
        chunks.append(selected)
lung = pd.concat(chunks).sort_index()
lung.index.name = 'ModelID'
lung.to_csv(OUT / 'lung_crispr_gene_effect.csv.gz', compression='gzip')

model = models.set_index('ModelID').loc[lung.index].reset_index()
luad = model.loc[model.OncotreeSubtype.eq('Lung Adenocarcinoma')].copy()
luad_ids = set(luad.ModelID)

profiles = pd.read_csv(BASE / 'OmicsProfiles.csv')
profiles = profiles.loc[profiles.Datatype.isin(['wes', 'wgs'])]
profile_to_model = profiles.set_index('ProfileID').ModelID.to_dict()
maf_columns = [
    'Tumor_Sample_Barcode', 'Hugo_Symbol', 'Variant_Classification',
    'Variant_Type', 'Protein_Change', 'Start_Position', 'Reference_Allele',
    'Tumor_Seq_Allele2'
]
maf = pd.read_csv(BASE / 'OmicsSomaticMutationsMAFProfile.maf', sep='\t',
                  usecols=maf_columns, low_memory=False)
egfr = maf.loc[maf.Hugo_Symbol.eq('EGFR')].copy()
egfr['ModelID'] = egfr.Tumor_Sample_Barcode.map(profile_to_model)
egfr = egfr.loc[egfr.ModelID.isin(luad_ids)]
egfr.to_csv(OUT / 'luad_egfr_mutations.csv', index=False)

noncoding = {"5'Flank", "3'Flank", "5'UTR", "3'UTR", 'RNA', 'Intron', 'IGR'}
functional = egfr.loc[~egfr.Variant_Classification.isin(noncoding)].copy()

def codon_number(change):
    match = re.search(r'p\.[A-Za-z*](\d+)', str(change))
    return int(match.group(1)) if match else np.nan

def classify_variants(group):
    changes = sorted(set(group.Protein_Change.dropna().astype(str)))
    ex19, l858r, t790m, other = [], [], [], []
    for row in group.itertuples():
        change = str(row.Protein_Change)
        codon = codon_number(change)
        in_ex19 = (
            row.Variant_Classification in {'In_Frame_Del', 'In_Frame_Ins'}
            and np.isfinite(codon) and 742 <= codon <= 759
        ) or (row.Variant_Classification in {'In_Frame_Del', 'In_Frame_Ins'} and bool(re.search(r'p\.E746|p\.L747|p\.R748|p\.E749|p\.A750', change)))
        if in_ex19:
            ex19.append(change)
        elif change == 'p.L858R':
            l858r.append(change)
        elif change == 'p.T790M':
            t790m.append(change)
        else:
            other.append(change)
    if ex19:
        genotype = 'exon19del'
    elif l858r:
        genotype = 'L858R'
    elif changes:
        genotype = 'other_EGFR'
    else:
        genotype = 'EGFR_WT'
    return pd.Series({
        'genotype': genotype,
        'egfr_protein_changes': ';'.join(changes),
        'exon19_changes': ';'.join(sorted(set(ex19))),
        'has_L858R': bool(l858r),
        'has_T790M': bool(t790m),
        'other_egfr_changes': ';'.join(sorted(set(other))),
        'n_egfr_variants': len(changes),
    })

has_profile = profiles.loc[profiles.ModelID.isin(luad_ids)].groupby('ModelID').size().rename('n_mutation_profiles')
annotations = functional.groupby('ModelID').apply(classify_variants, include_groups=False)
luad = luad.merge(has_profile, on='ModelID', how='left')
luad = luad.merge(annotations, on='ModelID', how='left')
luad['genotype'] = np.where(luad.n_mutation_profiles.isna(), 'no_mutation_profile',
                            luad.genotype.fillna('EGFR_WT'))
for col in ['egfr_protein_changes', 'exon19_changes', 'other_egfr_changes']:
    luad[col] = luad[col].fillna('')
luad['has_L858R'] = luad.has_L858R.fillna(False)
luad['has_T790M'] = luad.has_T790M.fillna(False)

effect_column = 'EGFR (1956)'
luad['EGFR_gene_effect'] = luad.ModelID.map(lung[effect_column])
rank_pct = {}
for model_id, row in lung.iterrows():
    values = row.dropna().to_numpy(dtype=float)
    score = row[effect_column]
    rank_pct[model_id] = float(np.mean(values > score)) if np.isfinite(score) else np.nan
luad['EGFR_depletion_percentile'] = luad.ModelID.map(rank_pct)
luad['EGFR_dependency_effect_lt_minus1'] = luad.EGFR_gene_effect < -1

for label, filename in [('nonessential_control', 'AchillesNonessentialControls.csv'),
                        ('common_essential_control', 'AchillesCommonEssentialControls.csv')]:
    genes = pd.read_csv(BASE / filename).Gene.tolist()
    present = [g for g in genes if g in lung.columns]
    luad[label + '_n_genes'] = len(present)
    luad[label + '_median'] = luad.ModelID.map(lung[present].median(axis=1))

expression_file = BASE / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv'
if expression_file.exists():
    expr_header = pd.read_csv(expression_file, nrows=0)
    first_col = expr_header.columns[0]
    expr_col = next((c for c in expr_header.columns if c.startswith('EGFR (')), None)
    if expr_col:
        expression_chunks = []
        for chunk in pd.read_csv(expression_file, usecols=[first_col, expr_col], chunksize=200):
            chunk = chunk.rename(columns={first_col: 'ModelID'})
            expression_chunks.append(chunk.loc[chunk.ModelID.isin(luad_ids)])
        expression = pd.concat(expression_chunks)
        luad['EGFR_log2_TPM_plus1'] = luad.ModelID.map(expression.set_index('ModelID')[expr_col])

luad.to_csv(OUT / 'luad_model_egfr_dependency.csv', index=False)

def bootstrap_ci(a, b, n_boot=20000, seed=1956):
    rng = np.random.default_rng(seed)
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    values = []
    for _ in range(n_boot):
        values.append(np.mean(rng.choice(a, len(a), replace=True)) -
                      np.mean(rng.choice(b, len(b), replace=True)))
    return np.quantile(values, [0.025, 0.975]).tolist()

def compare(mutant, wt, n_perm=50000):
    x = mutant.EGFR_gene_effect.dropna().to_numpy()
    y = wt.EGFR_gene_effect.dropna().to_numpy()
    if len(x) < 2 or len(y) < 2:
        return {}
    test = stats.ttest_ind(x, y, equal_var=False)
    u = stats.mannwhitneyu(x, y, alternative='two-sided')
    pooled_sd = np.sqrt(((len(x)-1)*np.var(x, ddof=1)+(len(y)-1)*np.var(y, ddof=1)) /
                        (len(x)+len(y)-2))
    observed = np.mean(x) - np.mean(y)
    rng = np.random.default_rng(1956)
    combined = np.concatenate([x, y])
    count = 0
    for _ in range(n_perm):
        perm = rng.permutation(combined)
        difference = perm[:len(x)].mean() - perm[len(x):].mean()
        count += abs(difference) >= abs(observed) - 1e-12
    return {
        'n_mutant': len(x), 'n_wt': len(y),
        'mutant_mean': float(np.mean(x)), 'wt_mean': float(np.mean(y)),
        'mutant_median': float(np.median(x)), 'wt_median': float(np.median(y)),
        'mean_difference_mutant_minus_wt': float(observed),
        'mean_difference_bootstrap95': bootstrap_ci(x, y),
        'hedges_g_mutant_minus_wt': float(observed / pooled_sd),
        'welch_t': float(test.statistic), 'welch_p': float(test.pvalue),
        'mannwhitney_U': float(u.statistic), 'mannwhitney_p': float(u.pvalue),
        'probability_mutant_effect_greater_than_wt': float(u.statistic/(len(x)*len(y))),
        'rank_biserial_dependency_mutant_greater': float(1 - 2*u.statistic/(len(x)*len(y))),
        'permutation_p_mean_difference': float((count+1)/(n_perm+1)),
        'mutant_fraction_effect_lt_minus1': float(np.mean(x < -1)),
        'wt_fraction_effect_lt_minus1': float(np.mean(y < -1)),
    }

groups = {g: luad.loc[luad.genotype.eq(g)] for g in ['exon19del', 'L858R', 'other_EGFR', 'EGFR_WT']}
results = {
    'release': 'DepMap 24Q2 Public, figshare article 25880521',
    'egfr_gene_effect_column': effect_column,
    'definitions': {
        'WT': 'LUAD model with WES/WGS profile and no EGFR variant outside noncoding classes in release MAF',
        'exon19del': 'In-frame exon-19 deletion/insertion or recurrent E746-A750/L747/A750 alteration; assigned before L858R',
        'L858R': 'p.L858R without exon19del; T790M co-occurrence retained and flagged',
        'effect_scale': 'Chronos gene effect: 0 at nonessential median and -1 at common-essential median; lower means stronger dependency',
        'depletion_percentile': 'fraction of genes with effect greater than EGFR; high values indicate more extreme EGFR depletion',
    },
    'group_sizes': {k: int(len(v)) for k, v in groups.items()},
    'comparisons': {}, 'control_summaries': {},
}
wt = groups['EGFR_WT']
for name in ['exon19del', 'L858R']:
    results['comparisons'][name + '_vs_WT'] = compare(groups[name], wt)
activating = luad.loc[luad.genotype.isin(['exon19del', 'L858R'])]
results['comparisons']['exon19del_or_L858R_vs_WT'] = compare(activating, wt)
pval_keys = [k for k in ['exon19del_vs_WT', 'L858R_vs_WT']
             if results['comparisons'][k].get('welch_p') is not None]
pvals = [results['comparisons'][k]['welch_p'] for k in pval_keys]
adjusted = multipletests(pvals, method='holm')[1].tolist() if pvals else []
results['holm_adjusted_welch_p_exon19_L858R'] = dict(zip(pval_keys, adjusted))
for name, group in groups.items():
    results['control_summaries'][name] = {
        'EGFR_effect_median': float(group.EGFR_gene_effect.median()),
        'EGFR_depletion_percentile_median': float(group.EGFR_depletion_percentile.median()),
        'nonessential_control_median_of_model_medians': float(group.nonessential_control_median.median()),
        'common_essential_control_median_of_model_medians': float(group.common_essential_control_median.median()),
        'EGFR_expression_median_log2TPM1': float(group.EGFR_log2_TPM_plus1.median()) if 'EGFR_log2_TPM_plus1' in group else None,
        'EGFR_expression_n': int(group.EGFR_log2_TPM_plus1.notna().sum()) if 'EGFR_log2_TPM_plus1' in group else 0,
    }
results['sensitivity'] = {
    name + '_without_T790M_vs_WT': compare(group.loc[~group.has_T790M], wt)
    for name, group in groups.items() if name in {'exon19del', 'L858R'}
}

import statsmodels.formula.api as smf
regression_data = luad.loc[luad.genotype.isin(['exon19del', 'L858R', 'EGFR_WT'])].copy()
regression_data['genotype'] = pd.Categorical(regression_data.genotype, categories=['EGFR_WT', 'exon19del', 'L858R'])
formula = 'EGFR_gene_effect ~ genotype + nonessential_control_median + common_essential_control_median'
if regression_data.EGFR_log2_TPM_plus1.notna().sum() >= 10:
    formula += ' + EGFR_log2_TPM_plus1'
regression = smf.ols(formula, data=regression_data).fit(cov_type='HC3')
results['regression'] = {
    'formula': formula, 'n': int(regression.nobs), 'r_squared': float(regression.rsquared),
    'coefficients': {k: {'estimate': float(v), 'p': float(regression.pvalues[k]),
                         'ci95': [float(x) for x in regression.conf_int().loc[k]]}
                     for k, v in regression.params.items()},
}
with open(OUT / 'depmap_results.json', 'w') as handle:
    json.dump(results, handle, indent=2)

print(json.dumps(results['group_sizes'], indent=2))
for name, result in results['comparisons'].items():
    print(name, json.dumps(result, indent=2))
print(json.dumps(results['control_summaries'], indent=2))
print('REGRESSION', json.dumps(results['regression'], indent=2))
cols = ['ModelID', 'CellLineName', 'genotype', 'EGFR_gene_effect', 'EGFR_depletion_percentile',
        'has_T790M', 'egfr_protein_changes', 'EGFR_log2_TPM_plus1',
        'nonessential_control_median', 'common_essential_control_median']
print(luad.loc[luad.genotype.ne('EGFR_WT'), [c for c in cols if c in luad]].sort_values(['genotype', 'EGFR_gene_effect']).to_string(index=False))
