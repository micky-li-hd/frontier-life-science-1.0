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
    marker_scores,
    prepare_expression,
    probe_map,
    read_matrix,
)


name = 'GSE84422-GPL570'
raw = read_matrix(GEO / f'{name}_series_matrix.txt.gz')
gene_info = load_gene_info()
annotation = Path('/app/analysis/data/hgu133a.db/inst/extdata/hgu133a.sqlite')
mapping = probe_map(annotation, gene_info)
expr, all_mapped = prepare_expression(raw, mapping, name)
meta = pd.read_csv(RES / f'{name}_full_metadata.tsv', sep='\t').set_index('gsm').loc[expr.columns].copy()

meta['braak'] = pd.to_numeric(meta['braak neurofibrillary tangle score'], errors='coerce')
meta.loc[~meta.braak.between(0, 6), 'braak'] = np.nan
meta['stage_numeric'] = meta.braak
meta['age'] = pd.to_numeric(meta.age, errors='coerce')
meta['pmi_minutes'] = pd.to_numeric(meta['postmortem interval minutes'], errors='coerce')
meta['ph'] = pd.to_numeric(meta.ph, errors='coerce')
meta['sexM'] = (meta.Sex.str.lower() == 'male').astype(int)
meta['region'] = meta['brain region']
meta['subject'] = meta['subject id'].astype(str)
meta['GLS'] = expr.loc['GLS'].reindex(meta.index)

rows = []
for region in ['Amygdala', 'Nucleus Accumbens']:
    ids = meta.index[meta.region == region]
    result = fit_robust(meta.loc[ids], 'GLS', ['braak', 'age', 'sexM', 'pmi_minutes', 'ph'])
    if result:
        result.update(dataset=name, region=region, gene='GLS')
        rows.append(result)

formula = 'GLS ~ braak + age + sexM + pmi_minutes + ph + C(region)'
work = meta[['GLS', 'braak', 'age', 'sexM', 'pmi_minutes', 'ph', 'region', 'subject']].dropna()
mixed = sm.MixedLM.from_formula(formula, groups='subject', data=work).fit(reml=True, method='lbfgs')
ci = mixed.conf_int().loc['braak']
rows.append({
    'n': len(work), 'term': 'braak', 'beta': mixed.params.braak, 'se': mixed.bse.braak,
    'p': mixed.pvalues.braak, 'ci_low': ci[0], 'ci_high': ci[1], 'r2': np.nan,
    'dataset': name, 'region': 'all_mixed_donor_intercept', 'gene': 'GLS',
})

assoc = pd.DataFrame(marker_scores(expr, meta, name, ['age', 'sexM', 'pmi_minutes', 'ph', 'region']))

result = fit_robust(
    meta, 'GLS',
    ['braak', 'age', 'sexM', 'pmi_minutes', 'ph', 'neuronal_synaptic', 'oligodendrocyte', 'microglial'],
)
if result:
    result.update(dataset=name, region='all_with_cell_scores_HC3', gene='GLS')
    rows.append(result)

probe_rows = []
for probe in all_mapped.loc[all_mapped.symbol == 'GLS', 'probe_id'].unique():
    dat = meta.copy()
    dat['probe_expression'] = raw.loc[probe].reindex(dat.index)
    result = fit_robust(dat, 'probe_expression', ['braak', 'age', 'sexM', 'pmi_minutes', 'ph'])
    if result:
        result.update(dataset=name, probe_id=probe)
        probe_rows.append(result)

if len(assoc):
    assoc['q_within_dataset_adjustment'] = np.nan
    for adjustment, idx in assoc.groupby('adjustment').groups.items():
        idx = list(idx)
        assoc.loc[idx, 'q_within_dataset_adjustment'] = multipletests(assoc.loc[idx, 'p'], method='fdr_bh')[1]

means = meta.groupby(['region', 'braak']).GLS.agg(['count', 'mean', 'std']).reset_index()
models = pd.DataFrame(rows)
models.to_csv(RES / 'GSE84422_gls_stage_models.tsv', sep='\t', index=False)
assoc.to_csv(RES / 'GSE84422_gls_marker_associations.tsv', sep='\t', index=False)
pd.DataFrame(probe_rows).to_csv(RES / 'GSE84422_gls_probe_models.tsv', sep='\t', index=False)
probe_df = pd.DataFrame(probe_rows)
probe_df['q_bh_across_5_probes'] = multipletests(probe_df.p, method='fdr_bh')[1]
probe_df.to_csv(RES / 'GSE84422_gls_probe_models.tsv', sep='\t', index=False)
means.to_csv(RES / 'GSE84422_gls_stage_means.tsv', sep='\t', index=False)
meta.to_csv(RES / 'GSE84422_analysis_metadata.tsv', sep='\t')

print('expression', expr.shape, 'metadata', meta.shape)
print('Braak counts', meta.braak.value_counts(dropna=False).sort_index().to_dict())
print('donors', meta.subject.nunique())
print('\nSTAGE MODELS\n', models.to_string(index=False))
print('\nPROBE MODELS\n', probe_df.to_string(index=False))
print('\nKEY ASSOCIATIONS\n', assoc[assoc.target.isin(['astro_reactivity', 'glutamatergic_postsynaptic', 'neuronal_synaptic'])][['adjustment', 'target', 'n', 'spearman_rho', 'p', 'q_within_dataset_adjustment']].to_string(index=False))
