import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, '/app/analysis/scripts')
import analyze_transcriptomics as at

DATA = Path('/app/analysis/data')
OUT = Path('/app/analysis/results')


def gene_map():
    con = sqlite3.connect(DATA / 'hugene10sttranscriptcluster.db/inst/extdata/hugene10sttranscriptcluster.sqlite')
    probes = pd.read_sql('select probe_id,gene_id from probes', con)
    hgnc = pd.read_csv(DATA / 'hgnc_test.txt', sep='\t', low_memory=False)
    hgnc = hgnc[hgnc['entrez_id'].notna()].copy()
    hgnc['entrez'] = hgnc['entrez_id'].astype(int).astype(str)
    mapping = probes.merge(hgnc[['entrez', 'symbol']], left_on='gene_id', right_on='entrez')
    counts = mapping.groupby('probe_id')['symbol'].nunique()
    mapping = mapping[~mapping['probe_id'].isin(set(counts[counts > 1].index))]
    return mapping.drop_duplicates('probe_id').set_index('probe_id')['symbol']


def cluster_ols_genome(expression, design, groups):
    x = design.to_numpy(float)
    y = expression.T.to_numpy(float)
    n, p = x.shape
    xtx_inv = np.linalg.inv(x.T @ x)
    beta = xtx_inv @ x.T @ y
    residual = y - x @ beta
    groups = np.asarray(groups)
    unique_groups = np.unique(groups)
    correction = (len(unique_groups) / (len(unique_groups) - 1)) * ((n - 1) / (n - p))
    result = {}
    for j, term in enumerate(design.columns):
        if term == 'intercept':
            continue
        variance = np.zeros(y.shape[1])
        a_j = xtx_inv[j, :]
        for group in unique_groups:
            idx = np.where(groups == group)[0]
            weights = x[idx, :] @ a_j
            score = weights @ residual[idx, :]
            variance += score ** 2
        se = np.sqrt(correction * variance)
        tval = beta[j] / se
        pval = 2 * stats.t.sf(np.abs(tval), df=len(unique_groups) - 1)
        result[f'beta_{term}'] = beta[j]
        result[f'se_{term}'] = se
        result[f'p_{term}'] = pval
    table = pd.DataFrame(result, index=expression.index)
    for column in table.columns:
        if column.startswith('p_'):
            table['bh_' + column[2:]] = at.bh_adjust(table[column])
    return table


def fit_map_t(expression, meta, design, groups):
    rows = []
    for adjusted in [False, True]:
        x = design.copy()
        if not adjusted:
            x = x.drop(columns=['neuron_score'], errors='ignore')
        fit = sm.OLS(expression.loc['MAPT', meta.index].astype(float), x).fit(
            cov_type='cluster', cov_kwds={'groups': groups}, use_t=True)
        ci = fit.conf_int().loc['AD']
        rows.append({'gene': 'MAPT', 'adjusted_neuron': adjusted, 'term': 'AD',
                     'beta': fit.params['AD'], 'se': fit.bse['AD'], 'ci_low': ci[0],
                     'ci_high': ci[1], 'p': fit.pvalues['AD'], 'n': len(meta),
                     'n_donors': meta.individual.nunique()})
    return rows


def matched_subset(meta):
    donor = meta.drop_duplicates('individual').copy()
    ad = donor[donor.disease == 'Alzheimers disease']
    control = donor[donor.disease == 'normal']
    cost = np.abs(ad.age.to_numpy()[:, None] - control.age.to_numpy()[None, :])
    invalid = (cost > 5) | (ad.male.to_numpy()[:, None] != control.male.to_numpy()[None, :])
    cost = cost + invalid * 1e6
    ii, jj = linear_sum_assignment(cost)
    pairs = [(ad.iloc[i].individual, control.iloc[j].individual)
             for i, j in zip(ii, jj) if not invalid[i, j]]
    keep = [x for pair in pairs for x in pair]
    subset = meta[meta.individual.isin(keep)].copy()
    subset['age_z'] = (subset.age - subset.age.mean()) / subset.age.std()
    return subset, pairs


def main():
    raw_meta = pd.read_csv(DATA / 'E-GEOD-36980.sdrf.txt', sep='\t', dtype=str)
    raw_meta = raw_meta.drop_duplicates('Assay Name').set_index('Assay Name', drop=False)
    files = sorted((DATA / 'GSE36980_tables').glob('GSM*_sample_table.txt'))
    series = []
    for path in files:
        frame = pd.read_csv(path, sep='\t', usecols=['ID_REF', 'VALUE'], dtype={'ID_REF': str})
        frame = frame.drop_duplicates('ID_REF').set_index('ID_REF')['VALUE']
        frame = pd.to_numeric(frame, errors='coerce')
        frame.name = path.name.split('_')[0]
        series.append(frame)
    matrix = pd.concat(series, axis=1).astype(float)
    print('raw matrix', matrix.shape, 'median sample value range',
          float(matrix.median().min()), float(matrix.median().max()))
    matrix = matrix.loc[matrix.notna().mean(axis=1) > 0.8]
    matrix = matrix.where(matrix.notna(), matrix.median(axis=1), axis=0)
    matrix = at.quantile_normalize(matrix)
    symbols = gene_map().reindex(matrix.index)
    common = symbols.notna()
    matrix = matrix.loc[common]
    symbols = symbols.loc[common]
    mad = matrix.sub(matrix.median(axis=1), axis=0).abs().median(axis=1)
    selection = pd.DataFrame({'probe': matrix.index, 'symbol': symbols.to_numpy(), 'mad': mad.to_numpy()})
    selection = selection.sort_values(['symbol', 'mad', 'probe'], ascending=[True, False, True])
    selection.to_csv(OUT / 'GSE36980_probe_selection.tsv', sep='\t', index=False)
    primary = selection.drop_duplicates('symbol').set_index('symbol')['probe']
    genes = matrix.loc[primary.to_numpy()].copy()
    genes.index = primary.index

    meta = at.metadata_frame(raw_meta, 'GSE36980')
    genes, meta = at.aligned_data(genes, meta)
    score, used = at.neuron_scores(genes, [g for g in at.NEURON_GENES if g != 'MAPT'])
    base = at.design_matrix(meta, neuron=score)
    genome = cluster_ols_genome(genes, base, meta.individual)
    genome.to_csv(OUT / 'GSE36980_transcriptome_cluster_models.tsv', sep='\t')

    map_rows = fit_map_t(genes, meta, base, meta.individual)
    probes = selection[selection.symbol == 'MAPT'].copy()
    probe_rows = []
    for _, probe in probes.iterrows():
        expression = matrix.loc[probe.probe, meta.index]
        fit = sm.OLS(expression, base).fit(cov_type='cluster', cov_kwds={'groups': meta.individual}, use_t=True)
        ci = fit.conf_int().loc['AD']
        probe_rows.append({'probe': probe.probe, 'mad': probe.mad, 'beta_AD': fit.params.AD,
                           'ci_low': ci[0], 'ci_high': ci[1], 'p': fit.pvalues.AD,
                           'n': len(meta), 'n_donors': meta.individual.nunique()})

    neuron_design = at.design_matrix(meta, neuron=None)
    neuron_fit = sm.OLS(score.loc[meta.index], neuron_design).fit(
        cov_type='cluster', cov_kwds={'groups': meta.individual}, use_t=True)
    ci = neuron_fit.conf_int().loc['AD']
    neuron_row = {'gene': 'NEURON_SCORE', 'adjusted_neuron': False, 'term': 'AD',
                  'beta': neuron_fit.params.AD, 'se': neuron_fit.bse.AD,
                  'ci_low': ci[0], 'ci_high': ci[1], 'p': neuron_fit.pvalues.AD,
                  'n': len(meta), 'n_donors': meta.individual.nunique()}

    matched, pairs = matched_subset(meta)
    matched_score = score.loc[matched.index]
    matched_design = at.design_matrix(matched, neuron=matched_score)
    matched_rows = fit_map_t(genes, matched, matched_design, matched.individual)
    matched_neuron_fit = sm.OLS(matched_score, at.design_matrix(matched, neuron=None)).fit(
        cov_type='cluster', cov_kwds={'groups': matched.individual})

    region_rows = []
    for region in sorted(meta.region.unique()):
        idx = meta.index[meta.region == region]
        sub = meta.loc[idx]
        design = at.design_matrix(sub, region=False)
        design = design.drop(columns=['age_z'])
        design['age_z'] = (sub.age - sub.age.mean()) / sub.age.std()
        fit = sm.OLS(genes.loc['MAPT', idx], design).fit(cov_type='HC3')
        ci = fit.conf_int().loc['AD']
        region_rows.append({'region': region, 'beta_AD': fit.params.AD,
                            'ci_low': ci[0], 'ci_high': ci[1], 'p': fit.pvalues.AD,
                            'n': len(sub), 'n_donors': sub.individual.nunique()})

    candidates = pd.DataFrame(map_rows + [neuron_row])
    candidates.to_csv(OUT / 'GSE36980_MAPT_and_neuron_effects.tsv', sep='\t', index=False)
    pd.DataFrame(probe_rows).to_csv(OUT / 'GSE36980_MAPT_all_probes.tsv', sep='\t', index=False)
    pd.DataFrame(matched_rows).to_csv(OUT / 'GSE36980_age_matched_MAPT.tsv', sep='\t', index=False)
    pd.DataFrame(region_rows).to_csv(OUT / 'GSE36980_region_MAPT.tsv', sep='\t', index=False)
    genes.to_csv(OUT / 'GSE36980_gene_log2.tsv', sep='\t')
    meta.to_csv(OUT / 'GSE36980_sample_metadata.tsv', sep='\t')

    donor = meta.drop_duplicates('individual')
    summary = {
        'n_samples': len(meta), 'n_donors': int(meta.individual.nunique()),
        'disease_samples': meta.disease.value_counts().to_dict(),
        'disease_donors': donor.disease.value_counts().to_dict(),
        'region_by_disease': pd.crosstab(meta.region, meta.disease).to_dict(),
        'age_by_disease_donors': donor.groupby('disease').age.agg(['count', 'mean', 'std', 'min', 'max']).to_dict('index'),
        'male_fraction_by_disease_donors': donor.groupby('disease').male.mean().to_dict(),
        'neuron_genes': used, 'n_genes': len(genes),
        'MAPT_genome': genome.loc['MAPT', ['beta_AD', 'se_AD', 'p_AD', 'bh_AD']].to_dict(),
        'matched_pairs': len(pairs),
        'matched_donor_ages': {
            'AD': [float(donor.set_index('individual').age[x]) for x, y in pairs],
            'control': [float(donor.set_index('individual').age[y]) for x, y in pairs]},
        'matched_neuron_AD_p': float(matched_neuron_fit.pvalues.AD),
        'matched_neuron_AD_beta': float(matched_neuron_fit.params.AD),
    }
    with open(OUT / 'GSE36980_summary.json', 'w') as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))
    print('\nMAPT models')
    print(candidates.to_string(index=False))
    print('\nMAPT probes')
    print(pd.DataFrame(probe_rows).to_string(index=False))
    print('\nMatched')
    print(pd.DataFrame(matched_rows).to_string(index=False))
    print('\nRegions')
    print(pd.DataFrame(region_rows).to_string(index=False))


if __name__ == '__main__':
    main()
