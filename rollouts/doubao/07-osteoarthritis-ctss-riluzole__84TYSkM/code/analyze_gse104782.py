import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path('/app')
RES = ROOT / 'analysis/results'
raw = pd.read_csv(ROOT / 'analysis/raw/GSE104782_allcells_UMI_count.txt.gz', sep='\t', index_col=0)
if raw.index.duplicated().any():
    raw = raw.groupby(level=0).sum()
raw = raw.apply(pd.to_numeric, downcast='integer')
total = raw.sum(axis=0)
nfeature = (raw > 0).sum(axis=0)
keep = (total >= 500) & (nfeature >= 200)
raw = raw.loc[:, keep]
meta = pd.DataFrame(index=raw.columns)
meta['donor'] = [x.split('_')[0] for x in meta.index]
meta['region'] = [x.split('_')[1].split('.')[0] for x in meta.index]
meta['total_UMI'] = total[raw.columns]
meta['nFeature'] = nfeature[raw.columns]
norm = np.log1p(raw.div(total[raw.columns], axis=1) * 1e4)
catabolic = [g for g in ['MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5', 'PLAU'] if g in norm.index]
z = norm.loc[catabolic].sub(norm.loc[catabolic].mean(axis=1), axis=0).div(norm.loc[catabolic].std(axis=1).replace(0, 1), axis=0)
meta['catabolic_score'] = z.mean(axis=0)
meta['CTSS_log'] = norm.loc['CTSS']
meta['CTSS_detected'] = raw.loc['CTSS'] > 0
rows = []
for donor, sub in meta.groupby('donor'):
    rho, p = stats.spearmanr(sub.CTSS_log, sub.catabolic_score)
    q75 = sub.catabolic_score.quantile(.75)
    q25 = sub.catabolic_score.quantile(.25)
    high = sub[sub.catabolic_score >= q75]
    low = sub[sub.catabolic_score <= q25]
    mmp13_rho, mmp13_p = stats.spearmanr(sub.CTSS_log, norm.loc['MMP13', sub.index])
    rows.append({'donor': donor, 'n_cells': len(sub), 'CTSS_detection': sub.CTSS_detected.mean(), 'rho_catabolic': rho, 'p_catabolic': p, 'rho_MMP13': mmp13_rho, 'p_MMP13': mmp13_p, 'high_minus_low_CTSS_log': high.CTSS_log.mean() - low.CTSS_log.mean(), 'high_detection': high.CTSS_detected.mean(), 'low_detection': low.CTSS_detected.mean()})
donor = pd.DataFrame(rows)
donor.to_csv(RES / 'gse104782_donor_analysis.csv', index=False)
region = meta.groupby(['donor', 'region']).agg(n_cells=('CTSS_log', 'size'), CTSS_log=('CTSS_log', 'mean'), CTSS_detection=('CTSS_detected', 'mean'), catabolic_score=('catabolic_score', 'mean')).reset_index()
region.to_csv(RES / 'gse104782_region_summary.csv', index=False)
rho_all, p_all = stats.spearmanr(meta.CTSS_log, meta.catabolic_score)
rho_mmp13, p_mmp13 = stats.spearmanr(meta.CTSS_log, norm.loc['MMP13'])
summary = {'dataset': 'GSE104782', 'raw_cells': int(len(total)), 'retained_cells': int(raw.shape[1]), 'genes': int(raw.shape[0]), 'donors': meta.donor.nunique(), 'regions': sorted(meta.region.unique()), 'catabolic_genes': catabolic, 'overall_rho_catabolic': float(rho_all), 'overall_p_catabolic': float(p_all), 'overall_rho_MMP13': float(rho_mmp13), 'overall_p_MMP13': float(p_mmp13), 'donor_median_rho_catabolic': float(donor.rho_catabolic.median()), 'donors_positive_quartile_contrast': int((donor.high_minus_low_CTSS_log > 0).sum()), 'CTSS_total_counts': int(raw.loc['CTSS'].sum())}
(RES / 'gse104782_summary.json').write_text(json.dumps(summary, indent=2))
meta.to_csv(RES / 'gse104782_cell_metadata.csv')
norm.loc[['CTSS', 'MMP13', 'MMP3', 'ADAMTS4', 'ADAMTS5', 'COL2A1', 'ACAN']].to_pickle(RES / 'gse104782_selected_lognorm.pkl')
print(donor.to_string(index=False))
print(region.to_string(index=False))
print(json.dumps(summary, indent=2))
