from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, spearmanr
from statsmodels.stats.multitest import multipletests

ROOT = Path('/app')
FILE = ROOT / 'analysis/raw/geo/GSE321679_Normalised_counts_all_samples.xlsx'
OUT = ROOT / 'analysis/processed'

def bh(pvalues):
    return multipletests(pvalues, method='fdr_bh')[1]

def compare(sheet, treatment_prefix, control_prefix, label):
    data = pd.read_excel(FILE, sheet_name=sheet)
    data.columns = [str(c).strip() for c in data.columns]
    value_columns = data.columns[2:]
    treated = [c for c in value_columns if c.startswith(treatment_prefix)]
    control = [c for c in value_columns if c.startswith(control_prefix)]
    assert len(treated) == 3 and len(control) == 3, (treated, control)
    values = data[value_columns].apply(pd.to_numeric, errors='coerce')
    keep = values.notna().all(axis=1)
    data = data.loc[keep].reset_index(drop=True)
    values = values.loc[keep].reset_index(drop=True)
    treatment_values = data[treated].to_numpy(float)
    control_values = data[control].to_numpy(float)
    delta = treatment_values.mean(axis=1) - control_values.mean(axis=1)
    tstat, pvalue = ttest_ind(treatment_values, control_values, axis=1, equal_var=False)
    result = data[['ENSEMBL', 'SYMBOL']].copy()
    result['log2FC_treated_minus_control'] = delta
    result['pvalue'] = pvalue
    result['qvalue'] = bh(np.nan_to_num(pvalue, nan=1.0))
    result.to_csv(OUT / f'k562_{label}_differential.tsv', sep='\t', index=False)
    summary = {
        'label': label, 'sheet': sheet, 'treated': treated, 'control': control,
        'genes_tested': int(len(result)),
        'q_lt_0.05': int((result.qvalue < 0.05).sum()),
        'q_lt_0.05_and_abs_log2FC_gt_1': int(((result.qvalue < 0.05) & (abs(delta) > 1)).sum()),
        'abs_log2FC_gt_1': int((abs(delta) > 1).sum()),
        'median_abs_log2FC': float(np.median(abs(delta))),
        'abl1_log2FC': float(result.loc[result.SYMBOL == 'ABL1', 'log2FC_treated_minus_control'].iloc[0]),
        'bcr_log2FC': float(result.loc[result.SYMBOL == 'BCR', 'log2FC_treated_minus_control'].iloc[0]),
    }
    return result.drop_duplicates('ENSEMBL').set_index('ENSEMBL')['log2FC_treated_minus_control'], summary

summaries = []
wt_im, s = compare('K562-WT- DMSO VS Imatinib', 'WT-imatinib', 'WT-DMSO', 'wt_imatinib_vs_dmso')
summaries.append(s)
ti_im, s = compare('K562-T315I-DMSO VS Imatinib', 'T315I-imatinib', 'T315I-DMSO', 't315i_imatinib_vs_dmso')
summaries.append(s)
wt_cas, s = compare('K562-WT NT VS T', 'WT-T-', 'WT-NT-', 'wt_cas13T_vs_NT')
summaries.append(s)
ti_cas, s = compare('K562-T315I NT VS T', 'T315I-T-', 'T315I-NT-', 't315i_cas13T_vs_NT')
summaries.append(s)
common = wt_im.index.intersection(ti_im.index)
rho_im = spearmanr(wt_im.loc[common], ti_im.loc[common]).statistic
common_cas = wt_cas.index.intersection(ti_cas.index)
rho_cas = spearmanr(wt_cas.loc[common_cas], ti_cas.loc[common_cas]).statistic
common_all = wt_im.index.intersection(wt_cas.index)
rho_wt_im_cas = spearmanr(wt_im.loc[common_all], wt_cas.loc[common_all]).statistic
print(json.dumps(summaries, indent=2))
print('Spearman WT vs T315I imatinib log2FC', rho_im, 'n', len(common))
print('Spearman WT vs T315I Cas13 log2FC', rho_cas, 'n', len(common_cas))
print('Spearman WT imatinib vs WT Cas13 log2FC', rho_wt_im_cas, 'n', len(common_all))
(OUT / 'k562_perturbation_summary.json').write_text(json.dumps({'comparisons': summaries,
    'spearman_wt_vs_t315i_imatinib_log2fc': rho_im,
    'spearman_wt_vs_t315i_cas13_log2fc': rho_cas,
    'spearman_wt_imatinib_vs_cas13_log2fc': rho_wt_im_cas}, indent=2))
