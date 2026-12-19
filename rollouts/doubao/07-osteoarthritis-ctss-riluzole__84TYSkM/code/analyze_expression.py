import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path('/app')
RES = ROOT / 'analysis/results'
counts = pd.read_pickle(RES / 'atlas_panel_counts.pkl')
meta = pd.read_csv(RES / 'atlas_cell_metadata.csv', index_col=0)
meta = meta.loc[counts.columns]
meta['nCount_RNA'] = pd.to_numeric(meta['nCount_RNA'])
meta['nFeature_RNA'] = pd.to_numeric(meta['nFeature_RNA'])
if (meta['nCount_RNA'] <= 0).any():
    raise RuntimeError('Nonpositive library size')

norm = np.log1p(counts.div(meta['nCount_RNA'], axis=1) * 1e4)
catabolic_genes = [g for g in ['MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5', 'PLAU'] if g in norm.index]
chondrocyte_genes = [g for g in ['COL2A1', 'ACAN', 'SOX9', 'COMP', 'HAPLN1'] if g in norm.index]

def zscore_rows(frame):
    values = frame.to_numpy(dtype=float)
    means = values.mean(axis=1, keepdims=True)
    sds = values.std(axis=1, keepdims=True)
    sds[sds == 0] = 1
    return pd.DataFrame((values - means) / sds, index=frame.index, columns=frame.columns)

znorm = zscore_rows(norm)
meta['catabolic_score'] = znorm.loc[catabolic_genes].mean(axis=0)
meta['chondrocyte_score'] = znorm.loc[chondrocyte_genes].mean(axis=0)
meta['CTSS_log'] = norm.loc['CTSS']
meta['CTSS_detected'] = counts.loc['CTSS'] > 0

state_rows = []
for state, idx in meta.groupby('celltype').groups.items():
    sub = meta.loc[idx]
    state_rows.append({
        'celltype': state,
        'n_cells': len(sub),
        'n_donors': sub['donor'].nunique(),
        'CTSS_mean_logCP10K': sub['CTSS_log'].mean(),
        'CTSS_detection_fraction': sub['CTSS_detected'].mean(),
        'CTSS_mean_raw_count': counts.loc['CTSS', idx].mean(),
        'COL2A1_detection': (counts.loc['COL2A1', idx] > 0).mean(),
        'ACAN_detection': (counts.loc['ACAN', idx] > 0).mean(),
        'SOX9_detection': (counts.loc['SOX9', idx] > 0).mean(),
        'PTPRC_detection': (counts.loc['PTPRC', idx] > 0).mean(),
        'PECAM1_detection': (counts.loc['PECAM1', idx] > 0).mean(),
        'LYZ_detection': (counts.loc['LYZ', idx] > 0).mean(),
        'catabolic_score': sub['catabolic_score'].mean(),
        'chondrocyte_score': sub['chondrocyte_score'].mean(),
    })
state_summary = pd.DataFrame(state_rows).sort_values('CTSS_mean_logCP10K', ascending=False)
state_summary.to_csv(RES / 'atlas_state_summary.csv', index=False)

correlations = []
for scope, sub in [('all', meta), ('OA', meta[meta.trait == 'OA']), ('Control', meta[meta.trait == 'Control'])]:
    rho, p = stats.spearmanr(sub['CTSS_log'], sub['catabolic_score'])
    correlations.append({'scope': scope, 'n': len(sub), 'rho': rho, 'p': p})
for state, sub in meta.groupby('celltype'):
    rho, p = stats.spearmanr(sub['CTSS_log'], sub['catabolic_score'])
    correlations.append({'scope': f'state:{state}', 'n': len(sub), 'rho': rho, 'p': p})
corr = pd.DataFrame(correlations)
corr.to_csv(RES / 'atlas_ctss_catabolic_correlations.csv', index=False)

donor_corr = []
for (donor, state), sub in meta[meta.trait == 'OA'].groupby(['donor', 'celltype']):
    if len(sub) >= 30 and sub['CTSS_detected'].sum() >= 5:
        rho, p = stats.spearmanr(sub['CTSS_log'], sub['catabolic_score'])
        donor_corr.append({'donor': donor, 'celltype': state, 'n': len(sub), 'rho': rho, 'p': p})
donor_corr = pd.DataFrame(donor_corr)
donor_corr.to_csv(RES / 'atlas_donor_state_correlations.csv', index=False)

contrast_rows = []
for donor, sub in meta[meta.trait == 'OA'].groupby('donor'):
    q75 = sub['catabolic_score'].quantile(0.75)
    q25 = sub['catabolic_score'].quantile(0.25)
    high = sub[sub.catabolic_score >= q75]
    low = sub[sub.catabolic_score <= q25]
    contrast_rows.append({
        'donor': donor,
        'n_high': len(high),
        'n_low': len(low),
        'high_CTSS_log': high['CTSS_log'].mean(),
        'low_CTSS_log': low['CTSS_log'].mean(),
        'high_minus_low': high['CTSS_log'].mean() - low['CTSS_log'].mean(),
        'high_detection': high['CTSS_detected'].mean(),
        'low_detection': low['CTSS_detected'].mean(),
        'detection_difference': high['CTSS_detected'].mean() - low['CTSS_detected'].mean(),
    })
contrasts = pd.DataFrame(contrast_rows)
wilcoxon_log = stats.wilcoxon(contrasts['high_minus_low'])
wilcoxon_det = stats.wilcoxon(contrasts['detection_difference'])
contrasts.to_csv(RES / 'atlas_donor_catabolic_quartile_contrasts.csv', index=False)

pseudo_records = []
for (donor, state), sub in meta.groupby(['donor', 'celltype']):
    idx = sub.index
    denominator = sub['nCount_RNA'].sum()
    summed = counts[idx].sum(axis=1)
    logcpm = np.log2(summed / denominator * 1e6 + 1)
    record = {'donor': donor, 'celltype': state, 'trait': sub['trait'].iloc[0], 'region': 'all', 'n_cells': len(sub)}
    for gene in ['CTSS'] + catabolic_genes + chondrocyte_genes:
        record[gene + '_logCPM'] = logcpm.loc[gene]
    pseudo_records.append(record)
pseudo = pd.DataFrame(pseudo_records)
for gene_set, name in [(catabolic_genes, 'catabolic'), (chondrocyte_genes, 'chondrocyte')]:
    columns = [g + '_logCPM' for g in gene_set]
    values = pseudo[columns].to_numpy()
    values = (values - values.mean(axis=0)) / values.std(axis=0)
    pseudo[name + '_pseudobulk_score'] = values.mean(axis=1)
pseudo.to_csv(RES / 'atlas_donor_state_pseudobulk.csv', index=False)
pseudo_corr = stats.spearmanr(pseudo['CTSS_logCPM'], pseudo['catabolic_pseudobulk_score'])
pseudo_oa = pseudo[pseudo.trait == 'OA']
pseudo_corr_oa = stats.spearmanr(pseudo_oa['CTSS_logCPM'], pseudo_oa['catabolic_pseudobulk_score'])
centered = pseudo.copy()
for col in ['CTSS_logCPM', 'catabolic_pseudobulk_score']:
    centered[col + '_donor_centered'] = centered[col] - centered.groupby('donor')[col].transform('mean')
within_donor_corr = stats.spearmanr(centered['CTSS_logCPM_donor_centered'], centered['catabolic_pseudobulk_score_donor_centered'])

disease_rows = []
for state, sub in pseudo.groupby('celltype'):
    oa = sub[sub.trait == 'OA']['CTSS_logCPM']
    control = sub[sub.trait == 'Control']['CTSS_logCPM']
    if len(control) >= 2:
        test = stats.mannwhitneyu(oa, control, alternative='two-sided')
        disease_rows.append({'celltype': state, 'n_OA_donors': len(oa), 'n_control_donors': len(control), 'OA_mean_logCPM': oa.mean(), 'control_mean_logCPM': control.mean(), 'OA_minus_control': oa.mean() - control.mean(), 'p': test.pvalue})
disease = pd.DataFrame(disease_rows)
disease['BH_FDR'] = multipletests(disease['p'], method='fdr_bh')[1]
disease = disease.sort_values('p')
disease.to_csv(RES / 'atlas_disease_state_pseudobulk_tests.csv', index=False)

summary = {
    'n_cells': len(meta),
    'n_OA_cells': int((meta.trait == 'OA').sum()),
    'n_control_cells': int((meta.trait == 'Control').sum()),
    'catabolic_genes': catabolic_genes,
    'chondrocyte_genes': chondrocyte_genes,
    'overall_spearman': {'rho': correlations[0]['rho'], 'p': correlations[0]['p']},
    'OA_spearman': {'rho': correlations[1]['rho'], 'p': correlations[1]['p']},
    'donor_state_correlation_median_rho': float(donor_corr['rho'].median()),
    'donor_state_correlation_n': len(donor_corr),
    'OA_donors_positive_quartile_log_contrast': int((contrasts.high_minus_low > 0).sum()),
    'OA_donors_total': len(contrasts),
    'quartile_log_contrast_mean': contrasts.high_minus_low.mean(),
    'quartile_log_wilcoxon_p': wilcoxon_log.pvalue,
    'quartile_detection_contrast_mean': contrasts.detection_difference.mean(),
    'quartile_detection_wilcoxon_p': wilcoxon_det.pvalue,
    'pseudobulk_spearman_all': {'rho': pseudo_corr.statistic, 'p': pseudo_corr.pvalue},
    'pseudobulk_spearman_OA': {'rho': pseudo_corr_oa.statistic, 'p': pseudo_corr_oa.pvalue},
    'within_donor_pseudobulk_spearman': {'rho': within_donor_corr.statistic, 'p': within_donor_corr.pvalue},
}
(RES / 'atlas_analysis_summary.json').write_text(json.dumps(summary, indent=2))
print('CATABOLIC GENES', catabolic_genes)
print('\nSTATE SUMMARY')
print(state_summary[['celltype', 'n_cells', 'CTSS_mean_logCP10K', 'CTSS_detection_fraction', 'COL2A1_detection', 'ACAN_detection', 'SOX9_detection', 'PTPRC_detection', 'PECAM1_detection', 'LYZ_detection', 'catabolic_score']].to_string(index=False))
print('\nTOP QUARTILE DONOR CONTRASTS')
print(contrasts[['donor', 'high_CTSS_log', 'low_CTSS_log', 'high_minus_low', 'high_detection', 'low_detection']].to_string(index=False))
print('\nDISEASE PSEUDOBULK')
print(disease.to_string(index=False))
print('\nSUMMARY')
print(json.dumps(summary, indent=2))
