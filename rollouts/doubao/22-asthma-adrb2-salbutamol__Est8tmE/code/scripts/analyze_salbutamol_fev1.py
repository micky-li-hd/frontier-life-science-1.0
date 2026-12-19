#!/usr/bin/env python3
"""Recompute paired FEV1 changes from Mendeley DataS1.xlsx (EBECA cohort)."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import openpyxl
from scipy import stats
import statsmodels.api as sm

DATA = Path('/app/analysis/data/DataS1_salbutamol_lung_function.xlsx')
OUT = Path('/app/analysis/results')
OUT.mkdir(exist_ok=True)
wb = openpyxl.load_workbook(DATA, read_only=True, data_only=True)
ws = wb['Sheet1']
records = []
for excel_row, row in enumerate(ws.iter_rows(min_row=3, max_row=100, values_only=True), start=3):
    if row[0] is None:
        continue
    if not str(row[0]).startswith('EBECA_'):
        continue
    records.append({
        'excel_row': excel_row,
        'id': row[0],
        'date': row[1],
        'height_cm': row[2],
        'weight_kg': row[3],
        'bmi': row[4],
        'gender': row[5],
        'age_years': row[6],
        'predicted_fev1_L': row[7],
        'pre_fev1_L': row[8],
        'pre_pct_pred': row[9],
        'post_fev1_L': row[10],
        'post_pct_pred': row[11],
        'provided_post_pre_ratio_pct': row[12],
        'provided_delta_L': row[13],
        'provided_delta_pct': row[14],
        'feno_ppb': row[15],
        'feno_variation': row[16],
        'provided_significant_response': row[17],
    })
df = pd.DataFrame(records)
df.to_csv(OUT / 'salbutamol_fev1_subjects_raw.csv', index=False)
valid = df[['pre_fev1_L', 'post_fev1_L']].notna().all(axis=1) & (df['pre_fev1_L'] > 0)
a = df[valid].copy()
a['delta_L'] = a['post_fev1_L'] - a['pre_fev1_L']
a['delta_pct_of_baseline'] = 100 * a['delta_L'] / a['pre_fev1_L']
a['post_pre_ratio_pct'] = 100 * a['post_fev1_L'] / a['pre_fev1_L']
a['recomputed_pre_pct_pred'] = 100 * a['pre_fev1_L'] / a['predicted_fev1_L']
a['recomputed_post_pct_pred'] = 100 * a['post_fev1_L'] / a['predicted_fev1_L']
a['subject_id'] = a['id'].str.replace(r'-\d+$', '', regex=True)
a['response_ge_10pct_baseline'] = a['delta_pct_of_baseline'] >= 10
a['baseline_lt_80pct_pred'] = a['pre_pct_pred'] < 80
a['baseline_lt_90pct_pred'] = a['pre_pct_pred'] < 90
a.to_csv(OUT / 'salbutamol_fev1_subjects_analyzed.csv', index=False)


def descriptive(x):
    x = np.asarray(x, dtype=float)
    return {
        'n': int(len(x)),
        'mean': float(np.mean(x)),
        'sd': float(np.std(x, ddof=1)),
        'median': float(np.median(x)),
        'q1': float(np.quantile(x, .25)),
        'q3': float(np.quantile(x, .75)),
        'min': float(np.min(x)),
        'max': float(np.max(x)),
    }


def paired_analysis(sub):
    pre = sub['pre_fev1_L'].to_numpy()
    post = sub['post_fev1_L'].to_numpy()
    delta = sub['delta_L'].to_numpy()
    pct = sub['delta_pct_of_baseline'].to_numpy()
    t = stats.ttest_rel(post, pre)
    w = stats.wilcoxon(post, pre, zero_method='wilcox', alternative='two-sided')
    mean_delta = delta.mean()
    se = stats.sem(delta)
    ci = stats.t.interval(0.95, len(delta) - 1, loc=mean_delta, scale=se)
    pct_t = stats.ttest_1samp(pct, 0)
    return {
        'pre_fev1_L': descriptive(pre),
        'post_fev1_L': descriptive(post),
        'delta_L': descriptive(delta),
        'delta_pct_of_baseline': descriptive(pct),
        'paired_t': {'statistic': float(t.statistic), 'p': float(t.pvalue)},
        'delta_L_mean_95ci': [float(ci[0]), float(ci[1])],
        'wilcoxon': {'statistic': float(w.statistic), 'p': float(w.pvalue)},
        'delta_pct_t_test_zero': {'statistic': float(pct_t.statistic), 'p': float(pct_t.pvalue)},
        'n_increase': int(np.sum(delta > 0)),
        'n_decrease': int(np.sum(delta < 0)),
        'n_unchanged': int(np.sum(np.isclose(delta, 0))),
        'n_ge_10pct_baseline': int(np.sum(pct >= 10)),
        'fraction_ge_10pct_baseline': float(np.mean(pct >= 10)),
        'n_ge_12pct_baseline': int(np.sum(pct >= 12)),
        'fraction_ge_12pct_baseline': float(np.mean(pct >= 12)),
    }

subject = (
    a.groupby('subject_id', as_index=False)
    .agg(
        n_visits=('id', 'size'),
        age_years=('age_years', 'mean'),
        gender=('gender', 'first'),
        pre_fev1_L=('pre_fev1_L', 'mean'),
        post_fev1_L=('post_fev1_L', 'mean'),
        pre_pct_pred=('pre_pct_pred', 'mean'),
        post_pct_pred=('post_pct_pred', 'mean'),
        delta_L=('delta_L', 'mean'),
        delta_pct_of_baseline=('delta_pct_of_baseline', 'mean'),
        response_ge_10pct_baseline=('response_ge_10pct_baseline', 'mean'),
    )
)
subject['baseline_lt_80pct_pred'] = subject['pre_pct_pred'] < 80
subject['baseline_lt_90pct_pred'] = subject['pre_pct_pred'] < 90
subject['mean_response_ge_10pct_baseline'] = subject['response_ge_10pct_baseline'] >= 0.5
subject.to_csv(OUT / 'salbutamol_fev1_subject_means.csv', index=False)

cluster_delta_L = sm.OLS(a['delta_L'], np.ones((len(a), 1))).fit(
    cov_type='cluster', cov_kwds={'groups': a['subject_id'], 'use_correction': True}
)
cluster_delta_pct = sm.OLS(a['delta_pct_of_baseline'], np.ones((len(a), 1))).fit(
    cov_type='cluster', cov_kwds={'groups': a['subject_id'], 'use_correction': True}
)

summary = {
    'source': 'Mendeley Data DOI 10.17632/rtv6mpf3kb version 4, DataS1.xlsx',
    'sha256': '17a261968547d5c5b760c3185f2776e49ca44c9275f02880c9ed140f1a41a84f',
    'n_rows_with_EBECA_id': int(len(df)),
    'n_valid_pairs': int(len(a)),
    'n_missing_pair': int((~valid).sum()),
    'duplicate_ids': int(df['id'].duplicated().sum()),
    'n_unique_subjects': int(a['subject_id'].nunique()),
    'n_extra_repeat_visits': int(len(a) - a['subject_id'].nunique()),
    'repeated_subject_ids': sorted(a.loc[a.duplicated('subject_id', keep=False), 'subject_id'].unique().tolist()),
    'provided_delta_L_max_abs_discrepancy': float((a['provided_delta_L'] - a['delta_L']).abs().max()),
    'provided_delta_pct_max_abs_discrepancy_percentage_points': float((a['provided_delta_pct'] - a['delta_pct_of_baseline']).abs().max()),
    'provided_ratio_pct_max_abs_discrepancy': float((a['provided_post_pre_ratio_pct'] - a['post_pre_ratio_pct']).abs().max()),
    'provided_response_label_agreement_with_recomputed_10pct': int((a['provided_significant_response'].astype(int) == a['response_ge_10pct_baseline'].astype(int)).sum()),
    'all_visits_descriptive_only': paired_analysis(a),
    'subject_means_primary': paired_analysis(subject),
    'visit_level_cluster_robust_intercept': {
        'delta_L_mean': float(cluster_delta_L.params[0]),
        'delta_L_95ci': [float(cluster_delta_L.conf_int().iloc[0, 0]), float(cluster_delta_L.conf_int().iloc[0, 1])],
        'delta_L_p': float(cluster_delta_L.pvalues[0]),
        'delta_pct_mean': float(cluster_delta_pct.params[0]),
        'delta_pct_95ci': [float(cluster_delta_pct.conf_int().iloc[0, 0]), float(cluster_delta_pct.conf_int().iloc[0, 1])],
        'delta_pct_p': float(cluster_delta_pct.pvalues[0]),
        'n_subject_clusters': int(a['subject_id'].nunique()),
    },
}
for label, mask in [
    ('baseline_pre_pct_pred_lt_80', a['baseline_lt_80pct_pred']),
    ('baseline_pre_pct_pred_ge_80', ~a['baseline_lt_80pct_pred']),
    ('baseline_pre_pct_pred_lt_90', a['baseline_lt_90pct_pred']),
    ('baseline_pre_pct_pred_ge_90', ~a['baseline_lt_90pct_pred']),
]:
    if mask.sum() >= 3:
        summary[label + '_visits'] = paired_analysis(a[mask])
for label, mask in [
    ('subject_mean_baseline_pre_pct_pred_lt_80', subject['baseline_lt_80pct_pred']),
    ('subject_mean_baseline_pre_pct_pred_ge_80', ~subject['baseline_lt_80pct_pred']),
    ('subject_mean_baseline_pre_pct_pred_lt_90', subject['baseline_lt_90pct_pred']),
    ('subject_mean_baseline_pre_pct_pred_ge_90', ~subject['baseline_lt_90pct_pred']),
]:
    if mask.sum() >= 3:
        summary[label] = paired_analysis(subject[mask])

spearman = stats.spearmanr(subject['pre_pct_pred'], subject['delta_pct_of_baseline'])
pearson = stats.pearsonr(subject['pre_pct_pred'], subject['delta_pct_of_baseline'])
summary['baseline_pct_pred_vs_delta_pct'] = {
    'spearman_rho': float(spearman.statistic), 'spearman_p': float(spearman.pvalue),
    'pearson_r': float(pearson.statistic), 'pearson_p': float(pearson.pvalue),
}
spearman_L = stats.spearmanr(subject['pre_pct_pred'], subject['delta_L'])
pearson_L = stats.pearsonr(subject['pre_pct_pred'], subject['delta_L'])
summary['baseline_pct_pred_vs_delta_L'] = {
    'spearman_rho': float(spearman_L.statistic), 'spearman_p': float(spearman_L.pvalue),
    'pearson_r': float(pearson_L.statistic), 'pearson_p': float(pearson_L.pvalue),
}
# Compare response by baseline <80% predicted, a descriptive post hoc stratification.
low = subject.loc[subject['baseline_lt_80pct_pred'], 'delta_pct_of_baseline']
high = subject.loc[~subject['baseline_lt_80pct_pred'], 'delta_pct_of_baseline']
mw = stats.mannwhitneyu(low, high, alternative='two-sided')
summary['baseline_lt80_vs_ge80_delta_pct_mannwhitney'] = {
    'analysis_unit': 'one mean value per subject',
    'low_n': int(len(low)), 'high_n': int(len(high)),
    'low_median_pct': float(low.median()), 'high_median_pct': float(high.median()),
    'U': float(mw.statistic), 'p': float(mw.pvalue),
}
(OUT / 'salbutamol_fev1_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
print('\nSubject-mean values:')
print(subject[['subject_id','age_years','gender','pre_fev1_L','post_fev1_L','pre_pct_pred','delta_L','delta_pct_of_baseline','response_ge_10pct_baseline']].to_string(index=False))
