#!/usr/bin/env python3
import csv
import gzip
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from openpyxl import load_workbook

ROOT = Path('/app')
GEO = ROOT / 'analysis/data/geo'
RES = ROOT / 'analysis/results'
CACHE = ROOT / 'analysis/cache'
CACHE.mkdir(parents=True, exist_ok=True)

MARKERS = {
    'astro_reactivity': ['GFAP', 'AQP4', 'VIM', 'CD44', 'C3', 'SERPINA3', 'HSPB1', 'CHI3L1'],
    'astro_homeostatic': ['ALDH1L1', 'SLC1A2', 'SLC1A3', 'GLUL'],
    'glutamatergic_postsynaptic': ['GRIN1', 'GRIN2B', 'GRIA1', 'GRIA2', 'CAMK2A', 'DLG4', 'HOMER1'],
    'neuronal_synaptic': ['RBFOX3', 'SNAP25', 'SYN1', 'SLC17A7', 'CAMK2A'],
    'oligodendrocyte': ['MBP', 'PLP1', 'MOBP'],
    'microglial': ['C1QA', 'C1QB', 'C1QC', 'TYROBP', 'AIF1', 'CX3CR1'],
}


def read_matrix(path):
    with gzip.open(path, 'rt') as handle:
        for line in handle:
            if line.startswith('!series_matrix_table_begin'):
                break
        frame = pd.read_csv(handle, sep='\t', quotechar='"', index_col=0)
    frame.index = frame.index.astype(str)
    frame.columns = frame.columns.astype(str)
    return frame.apply(pd.to_numeric, errors='coerce')


def load_gene_info():
    rows = {}
    with gzip.open(ROOT / 'analysis/data/Homo_sapiens.gene_info.gz', 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            rows[row['GeneID']] = row['Symbol']
    return rows


def probe_map(sqlite_path, gene_info):
    con = sqlite3.connect(sqlite_path)
    table = pd.read_sql_query('select probe_id, gene_id from probes', con)
    con.close()
    table['symbol'] = table['gene_id'].map(gene_info)
    return table.dropna(subset=['symbol'])[['probe_id', 'symbol']].drop_duplicates()


def platform_map(path):
    with gzip.open(path, 'rt') as handle:
        for line in handle:
            if line.startswith('!platform_table_begin'):
                header = next(handle).rstrip('\n').split('\t')
                id_idx = header.index('ID')
                symbol_idx = header.index('GeneSymbol')
                rows = []
                for line in handle:
                    if line.startswith('!platform_table_end'):
                        break
                    values = line.rstrip('\n').split('\t')
                    if len(values) > max(id_idx, symbol_idx) and values[symbol_idx]:
                        rows.append((values[id_idx], values[symbol_idx]))
                return pd.DataFrame(rows, columns=['probe_id', 'symbol']).drop_duplicates()
    raise RuntimeError(f'No platform table in {path}')


def prepare_expression(raw, mapping, name):
    mapping = mapping[mapping.probe_id.isin(raw.index)].copy()
    mapping = mapping.drop_duplicates(['probe_id', 'symbol'])
    common = mapping.probe_id.unique()
    raw = raw.loc[common]
    means = raw.mean(axis=1)
    mapping['mean_expression'] = mapping.probe_id.map(means)
    selected = mapping.sort_values('mean_expression', ascending=False).drop_duplicates('symbol')
    expr = raw.loc[selected.probe_id]
    expr.index = selected.symbol.to_numpy()
    expr = expr[~expr.index.duplicated(keep='first')]
    expr.to_pickle(CACHE / f'{name}_gene_expression.pkl')
    selected.to_csv(RES / f'{name}_selected_probes.tsv', sep='\t', index=False)
    all_mapped = raw.join(mapping.set_index('probe_id')[['symbol']])
    all_mapped.index.name = 'probe_id'
    all_mapped = all_mapped.reset_index()
    return expr, all_mapped


def maybe_log2(frame, name):
    positive = np.nanquantile(frame.to_numpy(), 0.99) > 50
    if positive:
        min_value = np.nanmin(frame.to_numpy())
        if min_value < 0:
            frame = frame - min_value + 1
        else:
            frame = frame + 1
        frame = np.log2(frame)
    print(f'{name}: log2_transformed={positive}, shape={frame.shape}, range={np.nanmin(frame.to_numpy()):.3f}..{np.nanmax(frame.to_numpy()):.3f}')
    return frame


def numeric(series):
    return pd.to_numeric(series, errors='coerce')


def fit_robust(dat, outcome, predictors):
    cols = [outcome] + predictors
    work = dat[cols].copy()
    for col in cols:
        if col == 'region':
            continue
        work[col] = pd.to_numeric(work[col], errors='coerce')
    work = work.dropna()
    if len(work) <= len(predictors) + 3:
        return None
    x = pd.get_dummies(work[predictors], drop_first=True, dtype=float)
    x = sm.add_constant(x, has_constant='add')
    model = sm.OLS(work[outcome], x).fit(cov_type='HC3', use_t=True)
    term = predictors[0]
    return {
        'n': len(work), 'term': term,
        'beta': model.params[term], 'se': model.bse[term], 'p': model.pvalues[term],
        'ci_low': model.conf_int().loc[term, 0], 'ci_high': model.conf_int().loc[term, 1],
        'r2': model.rsquared,
    }


def marker_scores(expr, sample_meta, dataset, covariates):
    rows = []
    available = {}
    for score_name, genes in MARKERS.items():
        present = [g for g in genes if g in expr.index]
        available[score_name] = present
        if len(present) < 2:
            continue
        z = expr.loc[present].apply(lambda row: (row - row.mean()) / row.std(ddof=0), axis=1)
        sample_meta[score_name] = z.mean(axis=0)
    if 'astro_reactivity' not in sample_meta:
        return rows
    targets = ['GLS'] + available['astro_reactivity'] + [
        'SLC1A2', 'SLC1A3', 'GLUL', 'GRIN1', 'GRIN2B', 'GRIA1', 'GRIA2',
        'CAMK2A', 'SLC17A7', 'SNAP25', 'SYN1', 'RBFOX3'
    ]
    targets = [g for g in dict.fromkeys(targets) if g in expr.index]
    control_sets = {
        'covariate_adjusted': covariates,
        'stage_adjusted': covariates + ['stage_numeric'],
        'stage_neuronal_oligo_adjusted': covariates + ['stage_numeric', 'neuronal_synaptic', 'oligodendrocyte'],
    }
    for adjustment, controls in control_sets.items():
        controls = [c for c in controls if c in sample_meta.columns]
        for target in targets:
            if target == 'GLS' or target in controls:
                continue
            work = sample_meta.copy()
            work['GLS_expression'] = expr.loc['GLS'].reindex(work.index)
            work['target_expression'] = expr.loc[target].reindex(work.index)
            cols = ['GLS_expression', 'target_expression'] + controls
            work = work[cols].copy()
            numeric_controls = [c for c in controls if c != 'region']
            for c in ['GLS_expression', 'target_expression'] + numeric_controls:
                work[c] = pd.to_numeric(work[c], errors='coerce')
            work = work.dropna()
            if len(work) < len(controls) + 8:
                continue
            if controls:
                x = pd.get_dummies(work[controls], drop_first=True, dtype=float)
                x = sm.add_constant(x, has_constant='add')
                gls_resid = sm.OLS(work.GLS_expression, x).fit().resid
                target_resid = sm.OLS(work.target_expression, x).fit().resid
            else:
                gls_resid = work.GLS_expression - work.GLS_expression.mean()
                target_resid = work.target_expression - work.target_expression.mean()
            rho, p = st.spearmanr(gls_resid, target_resid)
            pearson_r, pearson_p = st.pearsonr(gls_resid, target_resid)
            rows.append({
                'dataset': dataset, 'adjustment': adjustment, 'target': target,
                'n': len(work), 'spearman_rho': rho, 'p': p,
                'pearson_r': pearson_r, 'pearson_p': pearson_p,
                'controls': ';'.join(controls),
            })
        for score_name in ['astro_reactivity', 'glutamatergic_postsynaptic', 'neuronal_synaptic', 'microglial']:
            if score_name not in sample_meta or score_name in controls:
                continue
            work = sample_meta.copy()
            work['GLS_expression'] = expr.loc['GLS'].reindex(work.index)
            cols = ['GLS_expression', score_name] + controls
            work = work[cols].copy()
            for c in ['GLS_expression', score_name] + [c for c in controls if c != 'region']:
                work[c] = pd.to_numeric(work[c], errors='coerce')
            work = work.dropna()
            if len(work) < len(controls) + 8:
                continue
            if controls:
                x = pd.get_dummies(work[controls], drop_first=True, dtype=float)
                x = sm.add_constant(x, has_constant='add')
                gls_resid = sm.OLS(work.GLS_expression, x).fit().resid
                score_resid = sm.OLS(work[score_name], x).fit().resid
            else:
                gls_resid = work.GLS_expression - work.GLS_expression.mean()
                score_resid = work[score_name] - work[score_name].mean()
            rho, p = st.spearmanr(gls_resid, score_resid)
            rows.append({
                'dataset': dataset, 'adjustment': adjustment, 'target': score_name,
                'n': len(work), 'spearman_rho': rho, 'p': p,
                'pearson_r': np.nan, 'pearson_p': np.nan,
                'controls': ';'.join(controls),
            })
    return rows


def main():
    gene_info = load_gene_info()
    huex_map = probe_map(ROOT / 'analysis/data/huex10sttranscriptcluster.db/inst/extdata/huex10sttranscriptcluster.sqlite', gene_info)
    u133a_map = probe_map(ROOT / 'analysis/data/hgu133a.db/inst/extdata/hgu133a.sqlite', gene_info)
    agilent_map = platform_map(GEO / 'GPL24170_family.soft.gz')

    stage_rows, association_rows, group_rows, probe_rows = [], [], [], []

    name = 'GSE131617'
    raw = maybe_log2(read_matrix(GEO / 'GSE131617-GPL5175_series_matrix.txt.gz'), name)
    expr, all_mapped = prepare_expression(raw, huex_map, name)
    meta = pd.read_csv(RES / f'{name}_sample_metadata.tsv', sep='\t').set_index('gsm')
    meta = meta.loc[expr.columns].copy()
    rank = {'0': 0, 'I-II': 1, 'III-IV': 2, 'V-VI': 3}
    midpoint = {'0': 0, 'I-II': 1.5, 'III-IV': 3.5, 'V-VI': 5.5}
    meta['stage_numeric'] = meta['braak nft stage'].map(rank)
    meta['stage_midpoint'] = meta['braak nft stage'].map(midpoint)
    meta['sexM'] = (meta.Sex == 'M').astype(int)
    wb = load_workbook(GEO / 'GSE131617_subject_info.xlsx', data_only=True).active
    clinical = {}
    for row in wb.iter_rows(min_row=6, values_only=True):
        if isinstance(row[3], str) and row[3].startswith('BN_'):
            apoe = str(row[8]) if row[8] is not None else ''
            clinical[row[3]] = {'age': row[9], 'pmi': row[10], 'brain_weight': row[11],
                                'apoe4': apoe.count('4'), 'diagnosis': row[4]}
    for col in ['age', 'pmi', 'brain_weight', 'apoe4']:
        meta[col] = meta['subject id'].map(lambda x: clinical.get(x, {}).get(col, np.nan))
    meta['region'] = meta['tissue region'].str.extract(r'\((EC|FC|TC)\)')[0]
    print('\nGSE131617 clinical missing:', meta[['age', 'pmi', 'apoe4']].isna().sum().to_dict())
    print('GSE131617 GLS probes:', all_mapped.loc[all_mapped.symbol == 'GLS', 'probe_id'].unique().tolist())
    for probe in all_mapped.loc[all_mapped.symbol == 'GLS', 'probe_id'].unique():
        dat = meta.copy(); dat['expression'] = raw.loc[probe].reindex(dat.index)
        result = fit_robust(dat, 'expression', ['stage_numeric', 'age', 'pmi', 'sexM'])
        if result:
            result.update(dataset=name, region='all_probe', probe_id=probe)
            probe_rows.append(result)
    for region in ['EC', 'FC', 'TC']:
        ids = meta.index[meta.region == region]
        dat = meta.loc[ids].copy(); dat['GLS'] = expr.loc['GLS', ids]
        result = fit_robust(dat, 'GLS', ['stage_numeric', 'age', 'pmi', 'sexM'])
        result.update(dataset=name, region=region, gene='GLS')
        stage_rows.append(result)
        for stage, group in dat.groupby('braak nft stage', sort=False):
            group_rows.append({'dataset': name, 'region': region, 'stage': stage, 'n': len(group),
                               'GLS_mean': group.GLS.mean(), 'GLS_sd': group.GLS.std()})
    dat = meta.copy(); dat['GLS'] = expr.loc['GLS'].reindex(dat.index)
    formula = 'GLS ~ stage_numeric + age + pmi + sexM + C(region)'
    work = dat[['GLS', 'stage_numeric', 'age', 'pmi', 'sexM', 'region', 'subject id']].dropna()
    mixed = sm.MixedLM.from_formula(formula, groups='subject id', data=work).fit(reml=True, method='lbfgs')
    print('\nGSE131617 mixed model:', mixed.summary().tables[1].to_string())
    ci = mixed.conf_int().loc['stage_numeric']
    stage_rows.append({'dataset': name, 'region': 'all_mixed_donor_intercept', 'gene': 'GLS',
                       'n': len(work), 'beta': mixed.params['stage_numeric'], 'se': mixed.bse['stage_numeric'],
                       'p': mixed.pvalues['stage_numeric'], 'ci_low': ci[0], 'ci_high': ci[1], 'r2': np.nan})
    for score_name, genes in MARKERS.items():
        present = [g for g in genes if g in expr.index]
        z = expr.loc[present].apply(lambda row: (row - row.mean()) / row.std(ddof=0), axis=1)
        meta[score_name] = z.mean(axis=0)
    result = fit_robust(meta.assign(GLS=expr.loc['GLS'].reindex(meta.index)), 'GLS',
                        ['stage_numeric', 'age', 'pmi', 'sexM', 'neuronal_synaptic', 'oligodendrocyte', 'microglial'])
    result.update(dataset=name, region='all_with_cell_scores_HC3', gene='GLS')
    stage_rows.append(result)
    association_rows.extend(marker_scores(expr, meta, name, ['age', 'pmi', 'sexM', 'region']))
    meta.to_csv(RES / 'GSE131617_analysis_metadata.tsv', sep='\t')

    name = 'GSE106241'
    raw = maybe_log2(read_matrix(GEO / 'GSE106241_series_matrix.txt.gz'), name)
    expr, all_mapped = prepare_expression(raw, agilent_map, name)
    meta = pd.read_csv(RES / f'{name}_sample_metadata.tsv', sep='\t').set_index('gsm').loc[expr.columns].copy()
    meta['braak_actual'] = numeric(meta['braak stage'])
    meta['stage_numeric'] = meta.braak_actual.map({0: 0, 1: 1, 2: 1, 3: 2, 4: 2, 5: 3, 6: 3})
    meta['age'] = numeric(meta.age)
    meta['sexM'] = (numeric(meta['sex (1= female, 2= male)']) == 2).astype(int)
    meta['rin'] = numeric(meta['rna quality'])
    meta['apoe4'] = numeric(meta['apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)'])
    print('\nGSE106241 RIN values:', meta.rin.value_counts(dropna=False).to_dict())
    print('GSE106241 GLS probes:', all_mapped.loc[all_mapped.symbol == 'GLS', 'probe_id'].unique().tolist())
    dat = meta.copy(); dat['GLS'] = expr.loc['GLS'].reindex(dat.index)
    for predictors, label in [(['braak_actual', 'age', 'sexM', 'rin'], 'actual_Braak'),
                              (['stage_numeric', 'age', 'sexM', 'rin'], 'grouped_stage'),
                              (['braak_actual', 'age', 'sexM', 'rin', 'apoe4'], 'actual_Braak_apoe')]:
        result = fit_robust(dat, 'GLS', predictors)
        result.update(dataset=name, region='inferior_temporal_' + label, gene='GLS')
        stage_rows.append(result)
    for stage, group in dat.groupby('braak_actual'):
        group_rows.append({'dataset': name, 'region': 'inferior_temporal', 'stage': str(stage), 'n': len(group),
                           'GLS_mean': group.GLS.mean(), 'GLS_sd': group.GLS.std()})
    association_rows.extend(marker_scores(expr, meta, name, ['age', 'sexM', 'rin']))
    meta.to_csv(RES / 'GSE106241_analysis_metadata.tsv', sep='\t')

    name = 'GSE1297'
    raw = maybe_log2(read_matrix(GEO / 'GSE1297_series_matrix.txt.gz'), name)
    expr, all_mapped = prepare_expression(raw, u133a_map, name)
    meta = pd.read_csv(RES / f'{name}_sample_metadata.tsv', sep='\t').set_index('gsm').loc[expr.columns].copy()
    meta['braak_actual'] = numeric(meta.braak)
    meta['stage_numeric'] = meta.braak_actual.map({1: 1, 2: 1, 3: 2, 4: 2, 5: 3, 6: 3})
    meta['age'] = numeric(meta.age); meta['pmi'] = numeric(meta.pmi)
    meta['sexM'] = (meta.Sex == 'M').astype(int); meta['nft'] = numeric(meta.nft)
    dat = meta.copy(); dat['GLS'] = expr.loc['GLS'].reindex(dat.index)
    for predictors, label in [(['braak_actual', 'age', 'sexM', 'pmi'], 'actual_Braak'),
                              (['nft', 'age', 'sexM', 'pmi'], 'NFT_count')]:
        result = fit_robust(dat, 'GLS', predictors)
        result.update(dataset=name, region='hippocampal_CA1_' + label, gene='GLS')
        stage_rows.append(result)
    for stage, group in dat.groupby('braak_actual'):
        group_rows.append({'dataset': name, 'region': 'hippocampal_CA1', 'stage': str(stage), 'n': len(group),
                           'GLS_mean': group.GLS.mean(), 'GLS_sd': group.GLS.std()})
    association_rows.extend(marker_scores(expr, meta, name, ['age', 'sexM', 'pmi']))
    meta.to_csv(RES / 'GSE1297_analysis_metadata.tsv', sep='\t')

    stage_df = pd.DataFrame(stage_rows)
    assoc_df = pd.DataFrame(association_rows)
    if len(assoc_df):
        assoc_df['q_within_dataset_adjustment'] = np.nan
        for _, idx in assoc_df.groupby(['dataset', 'adjustment']).groups.items():
            idx = list(idx)
            assoc_df.loc[idx, 'q_within_dataset_adjustment'] = multipletests(assoc_df.loc[idx, 'p'], method='fdr_bh')[1]
    stage_df.to_csv(RES / 'gls_stage_models.tsv', sep='\t', index=False)
    assoc_df.to_csv(RES / 'gls_marker_associations.tsv', sep='\t', index=False)
    pd.DataFrame(group_rows).to_csv(RES / 'gls_stage_group_means.tsv', sep='\t', index=False)
    pd.DataFrame(probe_rows).to_csv(RES / 'gls_gse131617_all_probes.tsv', sep='\t', index=False)
    print('\nSTAGE RESULTS\n', stage_df.to_string(index=False))
    print('\nKEY MARKER ASSOCIATIONS\n', assoc_df[assoc_df.target.isin(['astro_reactivity', 'SLC1A2', 'GLUL', 'GRIN1', 'GRIN2B', 'CAMK2A', 'neuronal_synaptic'])].to_string(index=False))


if __name__ == '__main__':
    main()
