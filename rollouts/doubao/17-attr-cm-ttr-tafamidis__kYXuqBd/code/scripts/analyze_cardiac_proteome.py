#!/usr/bin/env python3
"""Reanalyze PXD058715 protein-group quantities against supplied case labels."""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf

ROOT = Path('/app/analysis')
RAW = ROOT / 'raw'
OUT = ROOT / 'processed'
OUT.mkdir(exist_ok=True)
REPORT = RAW / 'PXD058715_P23001_158samp_kj6_Report_2.xls.xlsx'
META = RAW / 'PXD058715_Sample-MetaData.xlsx'

proteins = pd.read_excel(REPORT)
metadata = pd.read_excel(META)
metadata['subject'] = metadata['Sample_Name'].str.extract(r'^((?:ATTR|AL)-\d+)')[0]
metadata['acquisition_date'] = metadata['Raw_Filename'].str.extract(r'P23001_(\d{6})_')[0]

quantity_columns = [c for c in proteins.columns if '.PG.Quantity' in str(c)]

def report_base(column):
    value = re.sub(r'^\[\d+\] ', '', str(column))
    return value.split('.PG.Quantity')[0]

metadata_by_base = {
    str(row.Raw_Filename).removesuffix('.tar'): row
    for row in metadata.itertuples(index=False)
}
column_to_meta = {}
for column in quantity_columns:
    base = report_base(column)
    if base in metadata_by_base:
        column_to_meta[column] = metadata_by_base[base]

if len(column_to_meta) != len(quantity_columns):
    raise RuntimeError(f'Matched {len(column_to_meta)} of {len(quantity_columns)} quantity columns')

samples = []
for column, row in column_to_meta.items():
    samples.append({
        'column': column,
        'base': report_base(column),
        'sample_name': row.Sample_Name,
        'subject': row.subject,
        'case_type': row.Case_Type,
        'acquisition_date': row.acquisition_date,
    })
sample_df = pd.DataFrame(samples)
sample_df = sample_df[sample_df.case_type.isin(['ATTR', 'AL'])].copy()

annotation_cols = ['PG.ProteinGroups', 'PG.Genes', 'PG.ProteinDescriptions']
mat = proteins[sample_df.column].apply(pd.to_numeric, errors='coerce')
mat.index = proteins['PG.ProteinGroups'].astype(str)
log_mat = np.log2(mat.where(mat > 0))

# Sample-wise median centering over proteins detected in that sample.
sample_medians = log_mat.median(axis=0, skipna=True)
norm_log = log_mat.subtract(sample_medians, axis=1)

case = sample_df.set_index('column').case_type
attr_cols = [c for c in sample_df.column if case[c] == 'ATTR']
al_cols = [c for c in sample_df.column if case[c] == 'AL']


def group_values(row, columns):
    values = pd.to_numeric(row[columns], errors='coerce').to_numpy(dtype=float)
    return values[np.isfinite(values)]


def cliffs_delta(x, y):
    x = np.asarray(x)
    y = np.asarray(y)
    comparisons = np.sign(x[:, None] - y[None, :])
    return float(comparisons.mean())


def ttr_details(gene, row_index):
    raw_row = log_mat.loc[row_index]
    norm_row = norm_log.loc[row_index]
    raw_attr = group_values(raw_row, attr_cols)
    raw_al = group_values(raw_row, al_cols)
    attr = group_values(norm_row, attr_cols)
    al = group_values(norm_row, al_cols)
    t_test = stats.ttest_ind(attr, al, equal_var=False)
    u_test = stats.mannwhitneyu(attr, al, alternative='two-sided')
    auc = stats.mannwhitneyu(attr, al, alternative='two-sided').statistic / (len(attr) * len(al))
    # Percentile rank of TTR among detected proteins within each sample.
    ranks = []
    for column in sample_df.column:
        values = log_mat[column]
        detected = values.dropna()
        value = values.loc[row_index]
        if np.isfinite(value):
            ranks.append((column, float((detected <= value).mean()), int(len(detected))))
    rank_df = pd.DataFrame(ranks, columns=['column', 'ttr_percentile', 'n_detected'])
    rank_df = rank_df.merge(sample_df[['column', 'case_type']], on='column')
    rank_attr = rank_df.loc[rank_df.case_type == 'ATTR', 'ttr_percentile']
    rank_al = rank_df.loc[rank_df.case_type == 'AL', 'ttr_percentile']
    return {
        'gene': gene,
        'protein_group': str(row_index),
        'n_ATTR': len(attr),
        'n_AL': len(al),
        'raw_median_log2_ATTR': float(np.median(raw_attr)),
        'raw_median_log2_AL': float(np.median(raw_al)),
        'normalized_mean_log2_ATTR': float(np.mean(attr)),
        'normalized_mean_log2_AL': float(np.mean(al)),
        'normalized_median_log2_ATTR': float(np.median(attr)),
        'normalized_median_log2_AL': float(np.median(al)),
        'difference_mean_log2': float(np.mean(attr) - np.mean(al)),
        'welch_t': float(t_test.statistic),
        'welch_p': float(t_test.pvalue),
        'mannwhitney_U': float(u_test.statistic),
        'mannwhitney_p': float(u_test.pvalue),
        'AUC_ATTR_greater': float(auc),
        'cliffs_delta': cliffs_delta(attr, al),
        'median_TTR_percentile_ATTR': float(rank_attr.median()),
        'median_TTR_percentile_AL': float(rank_al.median()),
        'percentile_mannwhitney_p': float(stats.mannwhitneyu(rank_attr, rank_al).pvalue),
    }


gene_series = proteins['PG.Genes'].fillna('').astype(str)
selected_genes = ['TTR', 'ALB', 'HBA1', 'HBA2', 'APCS', 'APOE', 'RBP4', 'AQP1', 'MYL3']
details = {}
for gene in selected_genes:
    mask = gene_series.str.split(';').apply(lambda values: gene in values)
    indices = proteins.index[mask]
    for idx in indices:
        details[f'{gene}:{proteins.loc[idx, "PG.ProteinGroups"]}'] = ttr_details(gene, proteins.loc[idx, "PG.ProteinGroups"])

# Proteome-wide scan on normalized log2 quantities, complete observations per protein.
scan_rows = []
for idx in proteins.index:
    row = norm_log.loc[proteins.loc[idx, 'PG.ProteinGroups']]
    attr = group_values(row, attr_cols)
    al = group_values(row, al_cols)
    if len(attr) < 10 or len(al) < 10:
        continue
    test = stats.ttest_ind(attr, al, equal_var=False)
    scan_rows.append({
        'protein_group': proteins.loc[idx, 'PG.ProteinGroups'],
        'genes': proteins.loc[idx, 'PG.Genes'],
        'description': proteins.loc[idx, 'PG.ProteinDescriptions'],
        'n_ATTR': len(attr),
        'n_AL': len(al),
        'mean_ATTR': float(np.mean(attr)),
        'mean_AL': float(np.mean(al)),
        'difference_log2': float(np.mean(attr) - np.mean(al)),
        't': float(test.statistic),
        'p': float(test.pvalue),
    })
scan = pd.DataFrame(scan_rows)
scan['BH_FDR'] = multipletests(scan.p, method='fdr_bh')[1]
scan['rank_p'] = scan.p.rank(method='min').astype(int)
scan['rank_effect_descending'] = scan.difference_log2.rank(ascending=False, method='min').astype(int)
scan = scan.sort_values('p')
scan.to_csv(OUT / 'cardiac_proteome_DE.tsv', sep='\t', index=False)

# Patient-level table for TTR and sample covariates.
ttr_idx = proteins.index[gene_series.str.split(';').apply(lambda values: 'TTR' in values)][0]
ttr_group = proteins.loc[ttr_idx, 'PG.ProteinGroups']
ttr_sample = sample_df.copy()
ttr_sample['log2_TTR_raw'] = [log_mat.loc[ttr_group, c] for c in ttr_sample.column]
ttr_sample['log2_TTR_median_norm'] = [norm_log.loc[ttr_group, c] for c in ttr_sample.column]
ttr_sample['sample_median_log2'] = [sample_medians[c] for c in ttr_sample.column]
ttr_sample.to_csv(OUT / 'cardiac_TTR_by_sample.tsv', sep='\t', index=False)

# Acquisition-date-adjusted sensitivity analysis.
model_data = ttr_sample[['log2_TTR_median_norm', 'case_type', 'acquisition_date']].dropna().copy()
model_data['ATTR'] = (model_data.case_type == 'ATTR').astype(int)
adjusted = smf.ols('log2_TTR_median_norm ~ ATTR + C(acquisition_date)', data=model_data).fit(cov_type='HC3')
mixed_dates = model_data.groupby('acquisition_date').case_type.nunique()
mixed_dates = mixed_dates[mixed_dates > 1].index
mixed = model_data[model_data.acquisition_date.isin(mixed_dates)].copy()
mixed_adjusted = smf.ols('log2_TTR_median_norm ~ ATTR + C(acquisition_date)', data=mixed).fit(cov_type='HC3')

summary = {
    'dataset': 'PXD058715',
    'source_report': REPORT.name,
    'protein_groups': int(len(proteins)),
    'quantity_columns_matched': int(len(quantity_columns)),
    'n_ATTR': len(attr_cols),
    'n_AL': len(al_cols),
    'unique_ATTR_subjects': int(sample_df.loc[sample_df.case_type == 'ATTR', 'subject'].nunique()),
    'unique_AL_subjects': int(sample_df.loc[sample_df.case_type == 'AL', 'subject'].nunique()),
    'acquisition_dates_total': int(model_data.acquisition_date.nunique()),
    'acquisition_dates_with_both_groups': int(len(mixed_dates)),
    'proteins_tested_welch': int(len(scan)),
    'proteins_FDR_0_05': int((scan.BH_FDR < 0.05).sum()),
    'TTR': details[f'TTR:{ttr_group}'],
    'TTR_rank_by_p': int(scan.loc[scan.protein_group == ttr_group, 'rank_p'].iloc[0]),
    'TTR_rank_by_effect_descending': int(scan.loc[scan.protein_group == ttr_group, 'rank_effect_descending'].iloc[0]),
    'TTR_BH_FDR': float(scan.loc[scan.protein_group == ttr_group, 'BH_FDR'].iloc[0]),
    'selected_proteins': details,
    'date_adjusted_all': {
        'n': int(adjusted.nobs),
        'ATTR_coefficient': float(adjusted.params['ATTR']),
        'robust_SE': float(adjusted.bse['ATTR']),
        'p': float(adjusted.pvalues['ATTR']),
    },
    'date_adjusted_mixed_dates': {
        'n': int(mixed_adjusted.nobs),
        'n_dates': int(mixed.acquisition_date.nunique()),
        'ATTR_coefficient': float(mixed_adjusted.params['ATTR']),
        'robust_SE': float(mixed_adjusted.bse['ATTR']),
        'p': float(mixed_adjusted.pvalues['ATTR']),
    },
    'limitations': [
        'Bulk endomyocardial biopsy protein abundance is not spatial proof of fibril localization.',
        'Age, sex, TTR genotype, disease stage and treatment are absent from the supplied metadata.',
        'AL is a disease comparator, not a healthy-myocardium control.',
    ],
}
(OUT / 'cardiac_proteome_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
