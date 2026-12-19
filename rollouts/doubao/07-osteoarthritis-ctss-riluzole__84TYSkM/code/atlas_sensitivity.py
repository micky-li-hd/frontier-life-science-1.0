import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

RES = Path('/app/analysis/results')
counts = pd.read_pickle(RES / 'atlas_panel_counts.pkl')
meta = pd.read_csv(RES / 'atlas_cell_metadata.csv', index_col=0).loc[counts.columns]
meta['nCount_RNA'] = pd.to_numeric(meta.nCount_RNA)
norm = np.log1p(counts.div(meta.nCount_RNA, axis=1) * 1e4)
catabolic = ['MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5', 'PLAU']
z = norm.loc[catabolic].sub(norm.loc[catabolic].mean(axis=1), axis=0).div(norm.loc[catabolic].std(axis=1).replace(0, 1), axis=0)
meta['catabolic_score'] = z.mean(axis=0)
meta['CTSS_log'] = norm.loc['CTSS']
meta['CTSS_detected'] = counts.loc['CTSS'] > 0
immune_genes = ['PTPRC', 'LYZ', 'C1QA', 'C1QB', 'C1QC', 'CD14', 'FCGR3A']
endo_genes = ['PECAM1', 'VWF', 'CDH5', 'KDR']
immune_positive = (counts.loc[immune_genes] > 0).any(axis=0)
endo_positive = (counts.loc[endo_genes] > 0).any(axis=0)
chondro_labels = ~meta.celltype.isin(['InfC', 'preInfC'])
sets = {
    'all_OA': meta.trait == 'OA',
    'exclude_InfC_preInfC': (meta.trait == 'OA') & chondro_labels,
    'exclude_any_immune_or_endothelial_marker': (meta.trait == 'OA') & ~immune_positive & ~endo_positive,
    'HomC_RegC_RepC_EC': (meta.trait == 'OA') & meta.celltype.isin(['HomC', 'RegC', 'RepC', 'EC']),
    'FC_preFC_HTC_preHTC': (meta.trait == 'OA') & meta.celltype.isin(['FC', 'preFC', 'HTC', 'preHTC']),
}
rows = []
for name, mask in sets.items():
    sub = meta[mask]
    rho, p = stats.spearmanr(sub.CTSS_log, sub.catabolic_score)
    positive_donors = 0
    donor_rhos = []
    for donor, cells in sub.groupby('donor'):
        if len(cells) > 30 and cells.CTSS_detected.sum() >= 5:
            donor_rho, _ = stats.spearmanr(cells.CTSS_log, cells.catabolic_score)
            donor_rhos.append(donor_rho)
        q75 = cells.catabolic_score.quantile(.75)
        q25 = cells.catabolic_score.quantile(.25)
        high = cells[cells.catabolic_score >= q75]
        low = cells[cells.catabolic_score <= q25]
        if high.CTSS_log.mean() > low.CTSS_log.mean():
            positive_donors += 1
    rows.append({'set': name, 'n_cells': len(sub), 'n_donors': sub.donor.nunique(), 'rho': rho, 'p': p, 'median_donor_rho': np.nanmedian(donor_rhos), 'donors_positive_quartile_direction': positive_donors, 'CTSS_detection': sub.CTSS_detected.mean(), 'CTSS_mean_log': sub.CTSS_log.mean()})
sensitivity = pd.DataFrame(rows)
sensitivity.to_csv(RES / 'atlas_chondrocyte_sensitivity.csv', index=False)

pseudo = pd.read_csv(RES / 'atlas_donor_state_pseudobulk.csv')
oa = pseudo[pseudo.trait == 'OA']
comparisons = []
for state in ['InfC', 'preInfC', 'preHTC', 'FC', 'HTC', 'preFC', 'ProC']:
    wide = oa[oa.celltype.isin([state, 'HomC'])].pivot(index='donor', columns='celltype', values='CTSS_logCPM').dropna()
    delta = wide[state] - wide['HomC']
    test = stats.wilcoxon(delta)
    comparisons.append({'comparison': f'{state}_minus_HomC', 'n_paired_OA_donors': len(delta), 'mean_delta_log2CPM': delta.mean(), 'median_delta_log2CPM': delta.median(), 'donors_positive': int((delta > 0).sum()), 'wilcoxon_p': test.pvalue})
comparisons = pd.DataFrame(comparisons)
comparisons.to_csv(RES / 'atlas_paired_state_CTSS_tests.csv', index=False)

marker_rows = []
for gene in ['CTSS', 'PTPRC', 'LYZ', 'C1QA', 'C1QB', 'C1QC', 'CD14', 'FCGR3A', 'PECAM1', 'VWF', 'CDH5', 'COL2A1', 'ACAN', 'SOX9', 'MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5', 'PLAU']:
    for state, idx in meta.groupby('celltype').groups.items():
        marker_rows.append({'gene': gene, 'celltype': state, 'mean_logCP10K': norm.loc[gene, idx].mean(), 'detection': (counts.loc[gene, idx] > 0).mean()})
markers = pd.DataFrame(marker_rows)
markers.to_csv(RES / 'atlas_marker_by_state.csv', index=False)

individual = []
for gene in ['MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5', 'PLAU', 'COL10A1', 'COL1A1', 'ACAN', 'COL2A1']:
    mask = sets['exclude_any_immune_or_endothelial_marker']
    rho, p = stats.spearmanr(meta.loc[mask, 'CTSS_log'], norm.loc[gene, mask])
    individual.append({'gene': gene, 'rho': rho, 'p': p})
individual = pd.DataFrame(individual)
individual.to_csv(RES / 'atlas_chondrocyte_individual_correlations.csv', index=False)

summary = {'immune_marker_positive_cells': int(immune_positive.sum()), 'endothelial_marker_positive_cells': int(endo_positive.sum()), 'either': int((immune_positive | endo_positive).sum()), 'sensitivity': rows, 'paired_state_comparisons': comparisons.to_dict('records'), 'individual_correlations': individual.to_dict('records')}
(RES / 'atlas_sensitivity_summary.json').write_text(json.dumps(summary, indent=2))
print('SENSITIVITY')
print(sensitivity.to_string(index=False))
print('\nPAIRED STATE COMPARISONS')
print(comparisons.to_string(index=False))
print('\nINDIVIDUAL CORRELATIONS AFTER MARKER EXCLUSION')
print(individual.to_string(index=False))
print('\nSELECTED DETECTION BY STATE')
print(markers[(markers.gene.isin(['CTSS','PTPRC','LYZ','C1QA','PECAM1','COL2A1','ACAN']))].pivot(index='celltype', columns='gene', values='detection').round(4).to_string())
