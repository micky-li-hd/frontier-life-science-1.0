import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

sys.path.insert(0, '/app/analysis/scripts')
import analyze_transcriptomics as at

BASE = Path('/app/analysis/data/PXD047324/ba24_partial/Erika_BA24_searches_Uniprot202004_DeqMS_phospho_v2-3_20200929_11.54')
OUT = Path('/app/analysis/results')


def sample_metadata(columns):
    sdrf = pd.read_csv('/app/analysis/data/PXD047324.sdrf.tsv', sep='\t', dtype=str)
    sdrf = sdrf[sdrf['comment[data file]'].str.contains('BA24', case=False, na=False)].copy()
    sdrf['set'] = sdrf['comment[data file]'].str.extract(r'(set\d+)')
    lookup = {}
    for _, row in sdrf.iterrows():
        lookup[(row['set'], row['comment[label]'])] = {
            'disease': row['characteristics[disease]'],
            'individual': row['characteristics[individual]'],
            'pooled': row['characteristics[pooled sample]'],
        }
    records = {}
    pattern = re.compile(r'_(set\d+)_tmt10plex_(\d+(?:N|C)?)$')
    for column in columns:
        match = pattern.search(column)
        if not match:
            continue
        setting, channel_number = match.groups()
        label = 'TMT' + channel_number
        key = (setting, label)
        if key not in lookup:
            continue
        info = lookup[key]
        if info['pooled'] == 'pooled':
            continue
        records[column] = {'set': setting, 'channel': label, **info}
    return pd.DataFrame.from_dict(records, orient='index')


def main():
    frame = pd.read_csv(BASE / 'genes_table.txt', sep='\t', low_memory=False)
    sample_columns = [c for c in frame.columns if re.search(r'_set\d+_tmt10plex_\d+(?:N|C)?$', c)
                      and 'Amount quanted' not in c]
    meta = sample_metadata(sample_columns)
    sample_columns = [c for c in sample_columns if c in meta.index]
    meta = meta.loc[sample_columns]
    print('samples', len(meta), meta.groupby(['set', 'disease']).size().to_dict())
    mapt_rows = frame[frame['Gene Name'].fillna('').str.split(';').apply(lambda x: 'MAPT' in x)]
    print('MAPT rows', len(mapt_rows))
    print(mapt_rows[['Gene Name', 'Protein ID(s)', 'Description']].to_string(index=False))
    long = mapt_rows[['Gene Name', 'Protein ID(s)'] + sample_columns].melt(
        id_vars=['Gene Name', 'Protein ID(s)'], var_name='column', value_name='value')
    long = long.merge(meta.reset_index().rename(columns={'index': 'column'}), on='column')
    long.to_csv(OUT / 'PXD047324_BA24_MAPT_protein_long.tsv', sep='\t', index=False)

    matrix = frame[sample_columns].apply(pd.to_numeric, errors='coerce')
    genes = frame['Gene Name'].fillna('').astype(str)
    valid = genes.ne('') & genes.ne('NA') & (matrix.notna().mean(axis=1) >= 0.8)
    matrix = matrix.loc[valid]
    genes = genes.loc[valid]
    matrix = matrix.where(matrix.notna(), matrix.median(axis=1), axis=0)
    mad = matrix.sub(matrix.median(axis=1), axis=0).abs().median(axis=1)
    selection = pd.DataFrame({'gene': genes.to_numpy(), 'row': matrix.index, 'mad': mad.to_numpy()})
    selection = selection.sort_values(['gene', 'mad'], ascending=[True, False]).drop_duplicates('gene')
    gene_matrix = matrix.loc[selection['row']].copy()
    gene_matrix.index = selection['gene']

    disease = pd.get_dummies(meta['disease'], prefix='disease', dtype=float)
    setting = pd.get_dummies(meta['set'], prefix='set', drop_first=True, dtype=float)
    base = pd.concat([disease, setting], axis=1)
    base.insert(0, 'intercept', 1.0)
    base = base.drop(columns=['disease_normal'])
    base = base.rename(columns={'disease_Alzheimer disease': 'AD', 'disease_Lewy body dementia': 'DLB',
                                'disease_Parkinson disease': 'PD'})
    neuron_available = [g for g in at.NEURON_GENES if g in gene_matrix.index]
    z = gene_matrix.loc[neuron_available].sub(gene_matrix.loc[neuron_available].mean(axis=1), axis=0)
    z = z.div(gene_matrix.loc[neuron_available].std(axis=1).replace(0, np.nan), axis=0)
    neuron_score = z.mean(axis=0)
    design = base.copy()
    design['neuron_score'] = neuron_score.reindex(design.index)
    design = design.astype(float)

    genome = at.vector_ols(gene_matrix, design)
    genome.to_csv(OUT / 'PXD047324_BA24_protein_transcriptome_style_models.tsv', sep='\t')
    rows = []
    for gene in ['MAPT', 'SNAP25', 'SYT1', 'NEFL', 'GFAP']:
        if gene not in gene_matrix.index:
            continue
        for adjusted in [False, True]:
            des = design if adjusted else design.drop(columns=['neuron_score'])
            fit = sm.OLS(gene_matrix.loc[gene], des).fit(cov_type='HC3')
            for term in ['AD', 'DLB', 'PD']:
                ci = fit.conf_int().loc[term]
                rows.append({'gene': gene, 'adjusted_neuron': adjusted, 'term': term,
                             'beta': fit.params[term], 'ci_low': ci[0], 'ci_high': ci[1],
                             'p': fit.pvalues[term], 'n': len(meta), 'sets': meta['set'].nunique()})
            for left, right in [('AD', 'DLB'), ('AD', 'PD')]:
                contrast = fit.t_test(f'{left} - {right} = 0')
                rows.append({'gene': gene, 'adjusted_neuron': adjusted, 'term': f'{left}_minus_{right}',
                             'beta': float(contrast.effect), 'ci_low': float(contrast.conf_int()[0, 0]),
                             'ci_high': float(contrast.conf_int()[0, 1]), 'p': float(contrast.pvalue),
                             'n': len(meta), 'sets': meta['set'].nunique()})
    candidates = pd.DataFrame(rows)
    candidates.to_csv(OUT / 'PXD047324_BA24_protein_candidates.tsv', sep='\t', index=False)
    print('neuron proteins', neuron_available, 'genes tested', len(gene_matrix))
    print(candidates[(candidates.gene == 'MAPT')].to_string(index=False))
    print('MAPT genome', genome.loc['MAPT', ['beta_AD', 'p_AD', 'bh_AD', 'beta_DLB', 'p_DLB', 'bh_DLB', 'beta_PD', 'p_PD', 'bh_PD']].to_dict())
    summary = {'n_samples': len(meta), 'disease_set_counts': {str(k): int(v) for k, v in meta.groupby(['set', 'disease']).size().items()},
               'neuron_proteins': neuron_available, 'n_proteins_tested': len(gene_matrix),
               'mapt_rows': len(mapt_rows)}
    with open(OUT / 'PXD047324_BA24_protein_summary.json', 'w') as handle:
        json.dump(summary, handle, indent=2)


if __name__ == '__main__':
    main()
