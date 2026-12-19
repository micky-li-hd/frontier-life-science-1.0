import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT = Path('/app')
RES = ROOT / 'analysis/results'
sheets = pd.read_excel(ROOT / 'analysis/raw/GSE114007_raw_counts.xlsx', sheet_name=None, index_col=0)
counts = pd.concat(sheets.values(), axis=1).astype(int)
condition = []
batch = []
for group, frame in sheets.items():
    for sample in frame.columns:
        condition.append((sample, group))
        batch.append((sample, 'Cart' if sample.startswith(('Normal_Cart', 'OA_Cart')) else 'numbered'))
meta = pd.DataFrame({'condition': dict(condition), 'batch': dict(batch)})
meta.index.name = 'sample'
meta.to_csv(RES / 'bulk_sample_metadata.csv')
keep = counts.sum(axis=1) >= 10
counts = counts.loc[keep]
dds = DeseqDataSet(counts=counts.T, metadata=meta, design='~batch + condition', ref_level=['condition', 'Normal'], n_cpus=4, quiet=True)
dds.deseq2()
stat = DeseqStats(dds, contrast=['condition', 'OA', 'Normal'], n_cpus=4, quiet=True)
stat.summary()
results = stat.results_df.sort_values('padj')
results.to_csv(RES / 'bulk_deseq2_OA_vs_Normal.csv')
normed = pd.DataFrame(dds.layers['normed_counts'], index=counts.columns, columns=counts.index)
lognorm = np.log2(normed + 1)
lognorm.to_pickle(RES / 'bulk_lognormalized.pkl')
ctss = results.loc['CTSS']
markers = ['CTSS', 'MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5', 'COL10A1', 'COL1A1', 'COL2A1', 'ACAN', 'PTPRC', 'LYZ', 'C1QA', 'CD68']
marker_results = results.loc[results.index.intersection(markers)].copy()
marker_results['gene'] = marker_results.index
marker_results.to_csv(RES / 'bulk_marker_deseq2.csv', index=False)

sample = meta.copy()
for gene in markers:
    if gene in lognorm.columns:
        sample[gene] = lognorm[gene]
catabolic = [g for g in ['MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5'] if g in lognorm.columns]
sample['catabolic_score'] = sum((sample[g] - sample[g].mean()) / sample[g].std() for g in catabolic) / len(catabolic)
immune = [g for g in ['PTPRC', 'LYZ', 'C1QA', 'CD68'] if g in lognorm.columns]
sample['immune_score'] = sum((sample[g] - sample[g].mean()) / sample[g].std() for g in immune) / len(immune)
associations = []
for gene in ['MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5', 'COL10A1', 'COL1A1', 'COL2A1', 'ACAN', 'catabolic_score', 'PTPRC', 'LYZ', 'C1QA', 'CD68', 'immune_score']:
    rho, p = stats.spearmanr(sample['CTSS'], sample[gene])
    formula = f'CTSS ~ {gene} + C(condition) + C(batch)'
    fit = smf.ols(formula, data=sample).fit(cov_type='HC3')
    associations.append({'feature': gene, 'spearman_rho': rho, 'spearman_p': p, 'adjusted_beta': fit.params[gene], 'adjusted_p': fit.pvalues[gene], 'n': len(sample)})
assoc = pd.DataFrame(associations)
assoc.to_csv(RES / 'bulk_ctss_associations.csv', index=False)
fit_immune = smf.ols('CTSS ~ C(condition) + C(batch) + immune_score', data=sample).fit(cov_type='HC3')
fit_ptprc = smf.ols('CTSS ~ C(condition) + C(batch) + PTPRC', data=sample).fit(cov_type='HC3')
summary = {
    'dataset': 'GSE114007',
    'n_OA': int((meta.condition == 'OA').sum()),
    'n_normal': int((meta.condition == 'Normal').sum()),
    'genes_tested_after_total_count_filter': int(keep.sum()),
    'design': '~batch + condition',
    'CTSS_log2FoldChange': float(ctss.log2FoldChange),
    'CTSS_lfcSE': float(ctss.lfcSE),
    'CTSS_pvalue': float(ctss.pvalue),
    'CTSS_padj': float(ctss.padj),
    'OA_minus_normal_log2CPM_unadjusted': float(sample[sample.condition == 'OA'].CTSS.mean() - sample[sample.condition == 'Normal'].CTSS.mean()),
    'condition_beta_after_immune_score_adjustment': float(fit_immune.params['C(condition)[T.OA]']),
    'condition_p_after_immune_score_adjustment': float(fit_immune.pvalues['C(condition)[T.OA]']),
    'condition_beta_after_PTPRC_adjustment': float(fit_ptprc.params['C(condition)[T.OA]']),
    'condition_p_after_PTPRC_adjustment': float(fit_ptprc.pvalues['C(condition)[T.OA]']),
}
(RES / 'bulk_summary.json').write_text(json.dumps(summary, indent=2))
print('MARKER DESEQ2')
print(marker_results[['gene', 'baseMean', 'log2FoldChange', 'lfcSE', 'pvalue', 'padj']].to_string(index=False))
print('\nCTSS ASSOCIATIONS')
print(assoc.to_string(index=False))
print('\nSUMMARY')
print(json.dumps(summary, indent=2))
