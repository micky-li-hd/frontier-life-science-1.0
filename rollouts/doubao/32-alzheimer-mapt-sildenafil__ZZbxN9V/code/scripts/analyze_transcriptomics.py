import json
import re
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path('/app/analysis')
DATA = ROOT / 'data'
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
NEURON_GENES = ['SNAP25', 'SYT1', 'RBFOX3', 'CAMK2A', 'GRIN1', 'GAD1', 'GAD2', 'SYN1', 'DNM1', 'SV2A']
MARKER_GENES = ['MAPT'] + NEURON_GENES + ['NEFL', 'GAP43', 'GFAP', 'AQP4', 'MBP', 'PLP1', 'ATF3', 'JUN']


def clean_number(value):
    if pd.isna(value):
        return np.nan
    match = re.search(r'-?\d+(?:\.\d+)?', str(value))
    return float(match.group()) if match else np.nan


def bh_adjust(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    result = np.full_like(pvalues, np.nan)
    valid = np.isfinite(pvalues)
    p = pvalues[valid]
    if len(p) == 0:
        return result
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.minimum(adjusted, 1)
    values = np.empty_like(adjusted)
    values[order] = adjusted
    result[valid] = values
    return result


def affy_symbol_map():
    con = sqlite3.connect(DATA / 'hgu133plus2.sqlite')
    probes = pd.read_sql('select probe_id,gene_id from probes', con)
    hgnc = pd.read_csv(DATA / 'hgnc_test.txt', sep='\t', low_memory=False)
    hgnc = hgnc[hgnc['entrez_id'].notna()].copy()
    hgnc['entrez'] = hgnc['entrez_id'].astype(int).astype(str)
    mapping = probes.merge(hgnc[['entrez', 'symbol']], left_on='gene_id', right_on='entrez')
    counts = mapping.groupby('probe_id')['symbol'].nunique()
    ambiguous = set(counts[counts > 1].index)
    mapping = mapping[~mapping['probe_id'].isin(ambiguous)]
    return mapping.drop_duplicates('probe_id').set_index('probe_id')['symbol']


def load_affy(sdrf_name, table_dir, platform='u133'):
    metadata = pd.read_csv(DATA / sdrf_name, sep='\t', dtype=str)
    if 'Assay Name' not in metadata.columns:
        metadata['Assay Name'] = metadata['Source Name'].str.extract(r'(GSM\d+)', expand=False)
    metadata = metadata.drop_duplicates('Assay Name').set_index('Assay Name', drop=False)
    files = sorted((DATA / table_dir).glob('GSM*_sample_table.txt'))
    series = []
    for path in files:
        frame = pd.read_csv(path, sep='\t', usecols=['ID_REF', 'VALUE'])
        frame = frame.drop_duplicates('ID_REF').set_index('ID_REF')['VALUE']
        frame = pd.to_numeric(frame, errors='coerce')
        frame.name = path.name.split('_')[0]
        series.append(frame)
    matrix = pd.concat(series, axis=1).astype(float)
    matrix = matrix.loc[matrix.notna().mean(axis=1) > 0.8]
    matrix = matrix.where(matrix.notna(), matrix.median(axis=1), axis=0)
    if platform == 'u133':
        matrix = np.log2(matrix.clip(lower=0.01))
    mapping = affy_symbol_map()
    symbols = mapping.reindex(matrix.index)
    return matrix, symbols, metadata


def quantile_normalize(matrix):
    values = matrix.to_numpy(copy=True)
    order = np.argsort(values, axis=0, kind='mergesort')
    sorted_values = np.take_along_axis(values, order, axis=0)
    reference = sorted_values.mean(axis=1)
    normalized = np.empty_like(values)
    replacement = np.broadcast_to(reference[:, None], values.shape)
    np.put_along_axis(normalized, order, replacement, axis=0)
    return pd.DataFrame(normalized, index=matrix.index, columns=matrix.columns)


def load_gse33000():
    metadata = pd.read_csv(DATA / 'E-GEOD-33000.sdrf.txt', sep='\t', dtype=str)
    disease_col = 'Characteristics [disease status]'
    metadata = metadata[metadata[disease_col].fillna('').str.strip().ne('')]
    metadata = metadata[metadata[disease_col].str.strip().ne('  ')]
    metadata = metadata.drop_duplicates('Assay Name').set_index('Assay Name', drop=False)
    files = sorted((DATA / 'GSE33000_tables').glob('GSM*_sample_table.txt'))
    series = []
    for path in files:
        frame = pd.read_csv(path, sep='\t', usecols=['Reporter Identifier', 'VALUE'], dtype={'Reporter Identifier': str})
        frame = frame.drop_duplicates('Reporter Identifier').set_index('Reporter Identifier')['VALUE']
        frame = pd.to_numeric(frame, errors='coerce')
        frame.name = path.name.split('_')[0]
        series.append(frame)
    matrix = pd.concat(series, axis=1).astype(float)
    matrix = matrix.loc[matrix.notna().mean(axis=1) > 0.8]
    matrix = matrix.where(matrix.notna(), matrix.median(axis=1), axis=0)
    matrix = matrix * np.log2(10)
    mapping = pd.read_csv(DATA / 'A-GEOD-4372_gene_map.tsv', sep='\t', dtype=str)
    counts = mapping.groupby('Reporter Name')['symbol'].nunique()
    ambiguous = set(counts[counts > 1].index)
    mapping = mapping[mapping['symbol'].notna() & ~mapping['Reporter Name'].isin(ambiguous)]
    symbols = mapping.drop_duplicates('Reporter Name').set_index('Reporter Name')['symbol']
    return matrix, symbols, metadata


def probe_to_gene(matrix, symbols):
    common = matrix.index.intersection(symbols.dropna().index)
    matrix = matrix.loc[common]
    symbols = symbols.loc[common]
    mad = matrix.sub(matrix.median(axis=1), axis=0).abs().median(axis=1)
    selection = pd.DataFrame({'probe': common, 'symbol': symbols.to_numpy(), 'mad': mad.to_numpy()})
    selection = selection.sort_values(['symbol', 'mad', 'probe'], ascending=[True, False, True])
    primary = selection.drop_duplicates('symbol').set_index('symbol')['probe']
    gene_matrix = matrix.loc[primary.to_numpy()].copy()
    gene_matrix.index = primary.index
    return gene_matrix, selection


def find_column(frame, name):
    if name in frame.columns:
        return name
    compact = re.sub(r'\s+', '', name).lower()
    for column in frame.columns:
        if re.sub(r'\s+', '', column).lower() == compact:
            return column
    raise KeyError(name)


def metadata_frame(metadata, dataset):
    result = pd.DataFrame(index=metadata.index)
    result['assay'] = metadata['Assay Name']
    if dataset == 'GSE33000':
        result['disease'] = metadata['Characteristics [disease status]'].str.strip()
        result['age'] = metadata[find_column(metadata, 'Characteristics [age]')].map(clean_number)
        result['sex'] = metadata[find_column(metadata, 'Characteristics [sex]')].str.strip().str.lower()
        result['region'] = 'prefrontal cortex'
        result['individual'] = metadata['Comment [Sample_title]']
    else:
        result['disease'] = metadata[find_column(metadata, 'Characteristics[disease]')].str.strip()
        result['age'] = metadata[find_column(metadata, 'Characteristics [age]')].map(clean_number)
        result['sex'] = metadata[find_column(metadata, 'Characteristics [sex]')].str.strip().str.lower()
        result['region'] = metadata[find_column(metadata, 'Characteristics[organism part]')].str.strip()
        result['individual'] = metadata[find_column(metadata, 'Characteristics[individual]')].str.strip()
        if dataset == 'GSE48350':
            result['braak'] = metadata['Characteristics[clinical information]'].map(braak_number)
            result['mmse'] = metadata['Comment [mmse]'].map(clean_number)
            result['batch'] = np.where(result.index.str.startswith('GSM300'), 'GSM300', 'GSM1176')
    return result


def braak_number(value):
    if pd.isna(value):
        return np.nan
    text = str(value)
    match = re.search(r'Braak stage (V-VI|VI|IV|V|III|II|I)', text)
    if not match:
        return np.nan
    stages = {'I': 1, 'II': 2, 'III': 3, 'IV': 4, 'V': 5, 'V-VI': 5.5, 'VI': 6}
    return stages[match.group(1)]


def aligned_data(gene_matrix, meta):
    samples = [x for x in gene_matrix.columns if x in meta.index]
    meta = meta.loc[samples].copy()
    expression = gene_matrix[samples]
    valid = meta[['age', 'sex', 'disease', 'region']].notna().all(axis=1)
    valid &= meta['sex'].isin(['male', 'female'])
    meta = meta.loc[valid].copy()
    expression = expression[meta.index]
    meta['male'] = (meta['sex'] == 'male').astype(float)
    meta['age_z'] = (meta['age'] - meta['age'].mean()) / meta['age'].std()
    return expression, meta


def neuron_scores(expression, genes):
    available = [g for g in genes if g in expression.index]
    z = expression.loc[available].sub(expression.loc[available].mean(axis=1), axis=0)
    z = z.div(expression.loc[available].std(axis=1).replace(0, np.nan), axis=0)
    return z.mean(axis=0), available


def design_matrix(meta, disease_terms=True, neuron=None, region=True):
    frame = pd.DataFrame(index=meta.index)
    frame['intercept'] = 1.0
    if disease_terms:
        diseases = sorted(meta['disease'].unique())
        if "Alzheimer's disease" in diseases or 'Alzheimers disease' in diseases:
            frame['AD'] = meta['disease'].isin(["Alzheimer's disease", 'Alzheimers disease']).astype(float)
        if "Huntington's disease" in diseases:
            frame['HD'] = (meta['disease'] == "Huntington's disease").astype(float)
    frame['age_z'] = meta['age_z']
    frame['male'] = meta['male']
    if region and meta['region'].nunique() > 1:
        dummies = pd.get_dummies(meta['region'], prefix='region', drop_first=True, dtype=float)
        frame = pd.concat([frame, dummies], axis=1)
    if neuron is not None:
        frame['neuron_score'] = neuron.loc[meta.index]
    return frame.astype(float)


def vector_ols(expression, design):
    y = expression.T.to_numpy()
    x = design.to_numpy()
    xtx_inv = np.linalg.inv(x.T @ x)
    beta = xtx_inv @ x.T @ y
    fitted = x @ beta
    residual = y - fitted
    n, p = x.shape
    sigma2 = (residual ** 2).sum(axis=0) / (n - p)
    se = np.sqrt(np.outer(sigma2, np.diag(xtx_inv)).T)
    beta = beta.T
    se = se.T
    tvalues = beta / se
    pvalues = 2 * stats.t.sf(np.abs(tvalues), df=n - p)
    result = {}
    for j, term in enumerate(design.columns):
        result[f'beta_{term}'] = beta[:, j]
        result[f'se_{term}'] = se[:, j]
        result[f'p_{term}'] = pvalues[:, j]
    if 'AD' in design and 'HD' in design:
        contrast_var = sigma2 * (xtx_inv[design.columns.get_loc('AD'), design.columns.get_loc('AD')]
                                  + xtx_inv[design.columns.get_loc('HD'), design.columns.get_loc('HD')]
                                  - 2 * xtx_inv[design.columns.get_loc('AD'), design.columns.get_loc('HD')])
        contrast_beta = beta[:, design.columns.get_loc('AD')] - beta[:, design.columns.get_loc('HD')]
        contrast_se = np.sqrt(contrast_var)
        result['beta_AD_minus_HD'] = contrast_beta
        result['se_AD_minus_HD'] = contrast_se
        result['p_AD_minus_HD'] = 2 * stats.t.sf(np.abs(contrast_beta / contrast_se), df=n - p)
    table = pd.DataFrame(result, index=expression.index)
    for col in table.columns:
        if col.startswith('p_'):
            table['bh_' + col[2:]] = bh_adjust(table[col])
    table['rank_p_AD'] = table['p_AD'].rank(method='min') if 'p_AD' in table else np.nan
    table['rank_p_AD_minus_HD'] = table['p_AD_minus_HD'].rank(method='min') if 'p_AD_minus_HD' in table else np.nan
    return table


def robust_candidate(expression, meta, gene, base_design, adjusted=True, cluster=False):
    design = base_design.copy()
    if adjusted:
        score, available = neuron_scores(expression, [g for g in NEURON_GENES if g != gene])
        design['neuron_score'] = score.loc[meta.index]
    else:
        design = design.drop(columns=['neuron_score'], errors='ignore')
    y = expression.loc[gene, meta.index].astype(float)
    if cluster:
        fit = sm.OLS(y, design).fit(cov_type='cluster', cov_kwds={'groups': meta['individual']})
    else:
        fit = sm.OLS(y, design).fit(cov_type='HC3')
    rows = []
    for term in design.columns:
        if term == 'intercept' or term.startswith('region_'):
            continue
        rows.append({
            'gene': gene, 'adjusted_neuron': adjusted, 'term': term,
            'beta': fit.params[term], 'se': fit.bse[term],
            'ci_low': fit.conf_int().loc[term, 0], 'ci_high': fit.conf_int().loc[term, 1],
            'p': fit.pvalues[term], 'n': len(meta),
            'n_individuals': meta['individual'].nunique(), 'r2': fit.rsquared,
        })
    if 'AD' in design and 'HD' in design:
        contrast = fit.t_test('AD - HD = 0')
        rows.append({
            'gene': gene, 'adjusted_neuron': adjusted, 'term': 'AD_minus_HD',
            'beta': float(contrast.effect), 'se': float(contrast.sd),
            'ci_low': float(contrast.conf_int()[0, 0]), 'ci_high': float(contrast.conf_int()[0, 1]),
            'p': float(contrast.pvalue), 'n': len(meta),
            'n_individuals': meta['individual'].nunique(), 'r2': fit.rsquared,
        })
    return rows


def run_case_control(dataset, expression, meta):
    expression, meta = aligned_data(expression, meta)
    expression.to_csv(OUT / f'{dataset}_gene_log2.tsv', sep='\t')
    meta.to_csv(OUT / f'{dataset}_sample_metadata.tsv', sep='\t')
    score, available = neuron_scores(expression, NEURON_GENES)
    base = design_matrix(meta, neuron=score)
    genome = vector_ols(expression, base)
    genome.to_csv(OUT / f'{dataset}_transcriptome_models.tsv', sep='\t')
    rows = []
    for gene in MARKER_GENES:
        if gene not in expression.index:
            continue
        for adjusted in [False, True]:
            rows.extend(robust_candidate(expression, meta, gene, base, adjusted=adjusted))
    neuron_design = design_matrix(meta, neuron=None)
    neuron_fit = sm.OLS(score.loc[meta.index], neuron_design).fit(cov_type='HC3')
    for term in ['AD', 'HD']:
        if term in neuron_fit.params:
            rows.append({
                'gene': 'NEURON_SCORE', 'adjusted_neuron': False, 'term': term,
                'beta': neuron_fit.params[term], 'se': neuron_fit.bse[term],
                'ci_low': neuron_fit.conf_int().loc[term, 0], 'ci_high': neuron_fit.conf_int().loc[term, 1],
                'p': neuron_fit.pvalues[term], 'n': len(meta),
                'n_individuals': meta['individual'].nunique(), 'r2': neuron_fit.rsquared,
            })
    candidates = pd.DataFrame(rows)
    candidates.insert(0, 'dataset', dataset)
    candidates.to_csv(OUT / f'{dataset}_candidate_effects.tsv', sep='\t', index=False)
    summary = {
        'dataset': dataset,
        'n_samples': int(len(meta)),
        'n_individuals': int(meta['individual'].nunique()),
        'disease_counts': meta['disease'].value_counts().to_dict(),
        'region_counts': {f'{region}|{disease}': int(count) for (region, disease), count in meta.groupby(['region', 'disease']).size().items()},
        'age_by_disease': meta.groupby('disease')['age'].agg(['count', 'mean', 'std']).to_dict('index'),
        'neuron_genes_used': available,
        'n_genes_tested': int(len(genome)),
    }
    return summary, genome, candidates, expression, meta, score


def run_gse48350_stage(expression, meta):
    expression, meta = aligned_data(expression, meta)
    meta = meta[meta['disease'] == 'Alzheimers disease'].copy()
    meta = meta[meta['braak'].notna()].copy()
    expression = expression[meta.index]
    score, available = neuron_scores(expression, NEURON_GENES)
    rows = []
    for gene in MARKER_GENES:
        if gene not in expression.index:
            continue
        for adjusted in [False, True]:
            base = pd.DataFrame(index=meta.index)
            base['intercept'] = 1.0
            base['braak'] = meta['braak']
            base['age_z'] = meta['age_z']
            base['male'] = meta['male']
            regions = pd.get_dummies(meta['region'], prefix='region', drop_first=True, dtype=float)
            base = pd.concat([base, regions], axis=1)
            rows.extend(robust_candidate(expression, meta, gene, base, adjusted=adjusted, cluster=True))
    result = pd.DataFrame(rows)
    result.insert(0, 'dataset', 'GSE48350_Braak')
    result.to_csv(OUT / 'GSE48350_braak_effects.tsv', sep='\t', index=False)
    mmse_meta = meta[meta['mmse'].notna()].copy()
    mmse_rows = []
    if len(mmse_meta) >= 20:
        mmse_expr = expression[mmse_meta.index]
        mmse_score, _ = neuron_scores(mmse_expr, NEURON_GENES)
        for gene in ['MAPT', 'SNAP25', 'SYT1', 'NEFL']:
            if gene not in mmse_expr.index:
                continue
            for adjusted in [False, True]:
                base = pd.DataFrame(index=mmse_meta.index)
                base['intercept'] = 1.0
                base['mmse'] = mmse_meta['mmse']
                base['age_z'] = mmse_meta['age_z']
                base['male'] = mmse_meta['male']
                base = pd.concat([base, pd.get_dummies(mmse_meta['region'], prefix='region', drop_first=True, dtype=float)], axis=1)
                rows_mmse = robust_candidate(mmse_expr, mmse_meta, gene, base, adjusted=adjusted, cluster=True)
                for row in rows_mmse:
                    if row['term'] == 'mmse':
                        mmse_rows.append(row)
        mmse_result = pd.DataFrame(mmse_rows)
        mmse_result.insert(0, 'dataset', 'GSE48350_MMSE')
        mmse_result.to_csv(OUT / 'GSE48350_mmse_effects.tsv', sep='\t', index=False)
    summary = {
        'n_samples': int(len(meta)),
        'n_donors': int(meta['individual'].nunique()),
        'braak_sample_counts': meta['braak'].value_counts().sort_index().to_dict(),
        'braak_donor_counts': meta.drop_duplicates('individual')['braak'].value_counts().sort_index().to_dict(),
        'region_counts': meta['region'].value_counts().to_dict(),
        'mmse_n_samples': int(len(mmse_meta)),
        'mmse_n_donors': int(mmse_meta['individual'].nunique()) if len(mmse_meta) else 0,
        'neuron_genes_used': available,
    }
    return summary, result


def main():
    summaries = {}
    all_candidates = []
    affy48350, symbols48350, meta48350_raw = load_affy('GSE48350.sdrf.txt', 'GSE48350_tables')
    gene48350, probes48350 = probe_to_gene(affy48350, symbols48350)
    probes48350.to_csv(OUT / 'GSE48350_probe_selection.tsv', sep='\t', index=False)
    meta48350 = metadata_frame(meta48350_raw, 'GSE48350')
    stage_summary, stage_effects = run_gse48350_stage(gene48350, meta48350)
    summaries['GSE48350_Braak'] = stage_summary

    affy5281, symbols5281, meta5281_raw = load_affy('E-GEOD-5281.sdrf.txt', 'GSE5281_tables')
    affy5281 = quantile_normalize(affy5281)
    gene5281, probes5281 = probe_to_gene(affy5281, symbols5281)
    probes5281.to_csv(OUT / 'GSE5281_probe_selection.tsv', sep='\t', index=False)
    meta5281 = metadata_frame(meta5281_raw, 'GSE5281')
    summary5281, genome5281, candidates5281, expr5281, meta5281, score5281 = run_case_control('GSE5281', gene5281, meta5281)
    summaries['GSE5281'] = summary5281
    all_candidates.append(candidates5281)
    region_rows = []
    for region in meta5281['region'].unique():
        region_meta = meta5281[meta5281['region'] == region].copy()
        region_expr = expr5281[region_meta.index]
        region_score, _ = neuron_scores(region_expr, NEURON_GENES)
        base = design_matrix(region_meta, neuron=region_score, region=False)
        for gene in ['MAPT', 'SNAP25', 'SYT1', 'NEFL']:
            if gene in region_expr.index:
                rows = robust_candidate(region_expr, region_meta, gene, base, adjusted=True)
                for row in rows:
                    row['region'] = region
                region_rows.extend(rows)
    region_result = pd.DataFrame(region_rows)
    region_result.insert(0, 'dataset', 'GSE5281_region')
    region_result.to_csv(OUT / 'GSE5281_region_effects.tsv', sep='\t', index=False)

    matrix33000, symbols33000, meta33000_raw = load_gse33000()
    gene33000, probes33000 = probe_to_gene(matrix33000, symbols33000)
    probes33000.to_csv(OUT / 'GSE33000_probe_selection.tsv', sep='\t', index=False)
    meta33000 = metadata_frame(meta33000_raw, 'GSE33000')
    summary33000, genome33000, candidates33000, expr33000, meta33000, score33000 = run_case_control('GSE33000', gene33000, meta33000)
    summaries['GSE33000'] = summary33000
    all_candidates.append(candidates33000)

    pd.concat(all_candidates, ignore_index=True).to_csv(OUT / 'all_case_control_candidates.tsv', sep='\t', index=False)
    with open(OUT / 'transcriptomic_summary.json', 'w') as handle:
        json.dump(summaries, handle, indent=2, default=str)
    print(json.dumps(summaries, indent=2, default=str))


if __name__ == '__main__':
    main()
