import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

RES = Path('/app/analysis/results')
counts = pd.read_pickle(RES / 'atlas_panel_counts.pkl')
meta = pd.read_csv(RES / 'atlas_cell_metadata.csv', index_col=0).loc[counts.columns]
meta['nCount_RNA'] = pd.to_numeric(meta.nCount_RNA)
norm = np.log1p(counts.div(meta.nCount_RNA, axis=1) * 1e4)
adata = ad.AnnData(X=np.array(norm.T.to_numpy(dtype=np.float32), copy=True), obs=meta.copy(), var=pd.DataFrame(index=norm.index))
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=30, svd_solver='arpack', random_state=20261217)
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=25, random_state=20261217)
sc.tl.leiden(adata, resolution=0.8, random_state=20261217, flavor='igraph', n_iterations=2, directed=False)
meta['own_cluster'] = adata.obs['leiden'].astype(str)
raw = counts
module_sets = {
    'immune': ['PTPRC', 'LYZ', 'C1QA', 'C1QB', 'C1QC', 'CD14', 'FCGR3A'],
    'endothelial': ['PECAM1', 'VWF', 'CDH5', 'KDR'],
    'chondrocyte': ['COL2A1', 'ACAN', 'SOX9', 'COMP', 'HAPLN1'],
    'catabolic': ['MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5', 'PLAU'],
}
for name, genes in module_sets.items():
    genes = [g for g in genes if g in norm.index]
    z = norm.loc[genes].sub(norm.loc[genes].mean(axis=1), axis=0).div(norm.loc[genes].std(axis=1).replace(0, 1), axis=0)
    meta[name + '_score'] = z.mean(axis=0)
rows = []
for cluster, sub in meta.groupby('own_cluster'):
    idx = sub.index
    rows.append({
        'cluster': cluster,
        'n_cells': len(sub),
        'n_donors': sub.donor.nunique(),
        'CTSS_mean_logCP10K': norm.loc['CTSS', idx].mean(),
        'CTSS_detection': (raw.loc['CTSS', idx] > 0).mean(),
        'PTPRC_detection': (raw.loc['PTPRC', idx] > 0).mean(),
        'LYZ_detection': (raw.loc['LYZ', idx] > 0).mean(),
        'C1QA_detection': (raw.loc['C1QA', idx] > 0).mean(),
        'PECAM1_detection': (raw.loc['PECAM1', idx] > 0).mean(),
        'COL2A1_detection': (raw.loc['COL2A1', idx] > 0).mean(),
        'ACAN_detection': (raw.loc['ACAN', idx] > 0).mean(),
        'SOX9_detection': (raw.loc['SOX9', idx] > 0).mean(),
        'immune_score': sub.immune_score.mean(),
        'endothelial_score': sub.endothelial_score.mean(),
        'chondrocyte_score': sub.chondrocyte_score.mean(),
        'catabolic_score': sub.catabolic_score.mean(),
    })
summary = pd.DataFrame(rows).sort_values('CTSS_mean_logCP10K', ascending=False)
summary.to_csv(RES / 'atlas_own_cluster_summary.csv', index=False)
meta[['own_cluster', 'immune_score', 'endothelial_score', 'chondrocyte_score', 'catabolic_score']].to_csv(RES / 'atlas_own_clusters.csv')
crosstab = pd.crosstab(meta.own_cluster, meta.celltype)
crosstab.to_csv(RES / 'atlas_own_cluster_vs_source_labels.csv')
top = summary.iloc[0]['cluster']
top_cells = meta[meta.own_cluster == top]
other_cells = meta[meta.own_cluster != top]
donor_rows = []
for donor, all_cells in meta[meta.trait == 'OA'].groupby('donor'):
    high = all_cells[all_cells.own_cluster == top]
    if len(high) == 0:
        continue
    high_counts = raw.loc['CTSS', high.index].sum()
    high_denom = high.nCount_RNA.sum()
    other = all_cells[all_cells.own_cluster != top]
    other_counts = raw.loc['CTSS', other.index].sum()
    other_denom = other.nCount_RNA.sum()
    high_log = np.log2(high_counts / high_denom * 1e6 + 1)
    other_log = np.log2(other_counts / other_denom * 1e6 + 1)
    donor_rows.append({'donor': donor, 'n_top': len(high), 'top_logCPM': high_log, 'other_logCPM': other_log, 'top_minus_other': high_log - other_log, 'top_detection': (raw.loc['CTSS', high.index] > 0).mean(), 'other_detection': (raw.loc['CTSS', other.index] > 0).mean()})
donor = pd.DataFrame(donor_rows)
donor.to_csv(RES / 'atlas_own_top_cluster_donor_pseudobulk.csv', index=False)
test = stats.wilcoxon(donor.top_minus_other) if len(donor) else None
out = {'method': 'PCA on 143 curated lineage/remodeling genes, 25 PCs, 15 neighbors, Leiden resolution 0.8; no source labels used for clustering', 'n_clusters': len(summary), 'highest_CTSS_cluster': str(top), 'highest_cluster_n_cells': len(top_cells), 'highest_cluster_CTSS_detection': float((raw.loc['CTSS', top_cells.index] > 0).mean()), 'other_cells_CTSS_detection': float((raw.loc['CTSS', other_cells.index] > 0).mean()), 'highest_cluster_PTPRC_detection': float((raw.loc['PTPRC', top_cells.index] > 0).mean()), 'highest_cluster_LYZ_detection': float((raw.loc['LYZ', top_cells.index] > 0).mean()), 'highest_cluster_C1QA_detection': float((raw.loc['C1QA', top_cells.index] > 0).mean()), 'highest_cluster_ACAN_detection': float((raw.loc['ACAN', top_cells.index] > 0).mean()), 'OA_donors_with_top_cluster': len(donor), 'OA_donors_top_higher_pseudobulk': int((donor.top_minus_other > 0).sum()), 'paired_pseudobulk_wilcoxon_p': float(test.pvalue) if test else None}
(RES / 'atlas_unsupervised_summary.json').write_text(json.dumps(out, indent=2))
print(summary[['cluster', 'n_cells', 'n_donors', 'CTSS_mean_logCP10K', 'CTSS_detection', 'PTPRC_detection', 'LYZ_detection', 'C1QA_detection', 'PECAM1_detection', 'ACAN_detection', 'catabolic_score']].to_string(index=False))
print('\nTOP CLUSTER DONORS')
print(donor.to_string(index=False))
print(json.dumps(out, indent=2))
