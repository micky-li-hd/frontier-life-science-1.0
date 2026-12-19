#!/usr/bin/env python3
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

from ad_stage_analysis import (
    GEO,
    RES,
    fit_robust,
    load_gene_info,
    maybe_log2,
    platform_map,
    probe_map,
    read_matrix,
)


gene_info = load_gene_info()
hgu133a = probe_map(Path('/app/analysis/data/hgu133a.db/inst/extdata/hgu133a.sqlite'), gene_info)
agilent = platform_map(GEO / 'GPL24170_family.soft.gz')
configs = [
    ('GSE106241', agilent, ['braak_actual', 'age', 'sexM', 'rin']),
    ('GSE1297', hgu133a, ['braak_actual', 'age', 'sexM', 'pmi']),
]
rows = []
for dataset, mapping, predictors in configs:
    raw = read_matrix(GEO / f'{dataset}_series_matrix.txt.gz')
    raw = maybe_log2(raw, dataset + '_probe_sensitivity')
    meta = pd.read_csv(RES / f'{dataset}_analysis_metadata.tsv', sep='\t', index_col=0)
    probes = mapping.loc[mapping.symbol == 'GLS', 'probe_id'].unique()
    for probe in probes:
        if probe not in raw.index:
            continue
        dat = meta.copy()
        dat['probe_expression'] = raw.loc[probe].reindex(dat.index)
        result = fit_robust(dat, 'probe_expression', predictors)
        if result:
            result.update(dataset=dataset, probe_id=probe)
            rows.append(result)

probe_models = pd.DataFrame(rows)
probe_models['q_within_dataset'] = np.nan
for dataset, idx in probe_models.groupby('dataset').groups.items():
    idx = list(idx)
    probe_models.loc[idx, 'q_within_dataset'] = multipletests(probe_models.loc[idx, 'p'], method='fdr_bh')[1]
probe_models.to_csv(RES / 'gls_bulk_probe_sensitivity.tsv', sep='\t', index=False)
print('ALL GLS PROBE MODELS\n', probe_models.to_string(index=False))

dataset = 'GSE1297'
expr = pd.read_pickle(Path('/app/analysis/cache/GSE1297_gene_expression.pkl'))
meta = pd.read_csv(RES / 'GSE1297_analysis_metadata.tsv', sep='\t', index_col=0)
predictors = ['braak_actual', 'age', 'sexM', 'pmi']
loo = []
for omitted in meta.index:
    ids = meta.index.drop(omitted)
    dat = meta.loc[ids].copy()
    dat['GLS'] = expr.loc['GLS', ids]
    result = fit_robust(dat, 'GLS', predictors)
    result['omitted_gsm'] = omitted
    result['omitted_braak'] = meta.loc[omitted, 'braak_actual']
    loo.append(result)
loo = pd.DataFrame(loo)
loo.to_csv(RES / 'GSE1297_gls_leave_one_out.tsv', sep='\t', index=False)
print('\nGSE1297 LEAVE-ONE-OUT range beta', loo.beta.min(), loo.beta.max(),
      'p', loo.p.min(), loo.p.max(), 'signs', loo.beta.gt(0).sum(), 'positive /', len(loo))
print('largest p removals\n', loo.sort_values('p', ascending=False).head(8)[['omitted_gsm', 'omitted_braak', 'n', 'beta', 'p']].to_string(index=False))

dat = meta[meta.braak_actual != 4].copy()
dat['GLS'] = expr.loc['GLS', dat.index]
result = fit_robust(dat, 'GLS', predictors)
print('\nEXCLUDE BRAAK 4\n', result)
work = dat[['GLS'] + predictors].dropna().copy()
x = sm.add_constant(work[predictors])
rlm = sm.RLM(work.GLS, x, M=sm.robust.norms.HuberT()).fit()
print('RLM beta', rlm.params.braak_actual, 'se', rlm.bse.braak_actual, 'p', rlm.pvalues.braak_actual)
