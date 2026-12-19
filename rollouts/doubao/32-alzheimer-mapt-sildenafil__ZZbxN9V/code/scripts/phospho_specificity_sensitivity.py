import glob
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from Bio import SeqIO

sys.path.insert(0, '/app/analysis/scripts')
import analyze_transcriptomics as at
import analyze_pxd047324_phosphosites as pp
import analyze_pxd047324_proteins as proteins

OUT = Path('/app/analysis/results')
GENES_PATH = Path('/app/analysis/data/PXD047324/ba24_partial/Erika_BA24_searches_Uniprot202004_DeqMS_phospho_v2-3_20200929_11.54/genes_table.txt')


def all_isoform_maps(base_sequence, local_sites, records):
    maps = []
    for record in records:
        sequence = str(record.seq)
        for start in [m.start() for m in re.finditer(re.escape(base_sequence), sequence)]:
            for site in local_sites:
                residue, number = site[0], int(site[1:])
                coordinate = start + number
                if 1 <= coordinate <= len(sequence) and sequence[coordinate - 1] == residue:
                    isoform = record.id.split('|')[1]
                    maps.append(f'{isoform}:{residue}{coordinate}')
    return ';'.join(sorted(set(maps)))


def fit_feature(y, meta, covariates):
    frame = meta.copy()
    frame['y'] = pd.to_numeric(y, errors='coerce')
    for name, values in covariates.items():
        frame[name] = values.reindex(frame.index)
    needed = ['y'] + list(covariates)
    frame = frame.dropna(subset=needed)
    counts = frame['disease'].value_counts()
    required = ['Alzheimer disease', 'normal', 'Parkinson disease', 'Lewy body dementia']
    if len(frame) < 12 or min(counts.get(x, 0) for x in required) < 2:
        return None
    disease = pd.get_dummies(frame['disease'], prefix='disease', dtype=float)
    setting = pd.get_dummies(frame['set'], prefix='set', drop_first=True, dtype=float)
    x = pd.concat([disease, setting], axis=1)
    x.insert(0, 'intercept', 1.0)
    x = x.drop(columns=['disease_normal']).rename(columns={
        'disease_Alzheimer disease': 'AD', 'disease_Lewy body dementia': 'DLB',
        'disease_Parkinson disease': 'PD'})
    for name in covariates:
        x[name] = frame[name]
    x = x.astype(float)
    if np.linalg.matrix_rank(x) < x.shape[1]:
        return None
    fit = sm.OLS(frame['y'], x).fit(cov_type='HC3')
    rows = []
    for term in ['AD', 'DLB', 'PD']:
        ci = fit.conf_int().loc[term]
        rows.append({'term': term, 'beta': fit.params[term], 'ci_low': ci[0],
                     'ci_high': ci[1], 'p': fit.pvalues[term], 'n': len(frame)})
    for left, right in [('AD', 'DLB'), ('AD', 'PD')]:
        contrast = fit.t_test(f'{left} - {right} = 0')
        ci = contrast.conf_int()
        rows.append({'term': f'{left}_minus_{right}',
                     'beta': float(np.asarray(contrast.effect).ravel()[0]),
                     'ci_low': float(ci[0, 0]), 'ci_high': float(ci[0, 1]),
                     'p': float(np.asarray(contrast.pvalue).ravel()[0]), 'n': len(frame)})
    for row in rows:
        row['n_AD'] = int(counts.get('Alzheimer disease', 0))
        row['n_DLB'] = int(counts.get('Lewy body dementia', 0))
        row['n_PD'] = int(counts.get('Parkinson disease', 0))
        row['n_control'] = int(counts.get('normal', 0))
    return rows


def main():
    peptide_path = glob.glob('/app/analysis/data/PXD047324/ba24_full/**/ptm_peptidetable.txt', recursive=True)[0]
    psm_path = peptide_path.replace('ptm_peptidetable', 'ptm_psmtable')
    peptides = pd.read_csv(peptide_path, sep='\t', low_memory=False)
    psms = pd.read_csv(psm_path, sep='\t', low_memory=False)
    tau_psms = psms[psms['Gene Name'].fillna('').eq('MAPT')]
    min_flr = tau_psms.groupby('Peptide')['Top PTM FLR'].min()
    tau = peptides[peptides['Protein(s)'].fillna('').str.contains('P10636|TAU_HUMAN')].copy()
    channels = [c for c in peptides.columns if re.match(r'set\d+_tmt10plex_\d+(?:N|C)?$', c)]
    meta = pp.channel_metadata(channels)
    channels = [c for c in channels if c in meta.index]
    meta = meta.loc[channels]

    genes = pd.read_csv(GENES_PATH, sep='\t', low_memory=False)
    protein_channels = [c for c in genes.columns if re.search(r'_set\d+_tmt10plex_\d+(?:N|C)?$', c)]
    protein_meta = proteins.sample_metadata(protein_channels)
    protein_channels = [c for c in protein_channels if c in protein_meta.index]
    matrix = genes[protein_channels].apply(pd.to_numeric, errors='coerce')
    gene_names = genes['Gene Name'].fillna('').astype(str)
    valid = gene_names.ne('') & gene_names.ne('NA') & (matrix.notna().mean(axis=1) >= 0.8)
    matrix = matrix.loc[valid]
    gene_names = gene_names.loc[valid]
    matrix = matrix.where(matrix.notna(), matrix.median(axis=1), axis=0)
    mad = matrix.sub(matrix.median(axis=1), axis=0).abs().median(axis=1)
    selection = pd.DataFrame({'gene': gene_names.to_numpy(), 'row': matrix.index, 'mad': mad.to_numpy()})
    selection = selection.sort_values(['gene', 'mad'], ascending=[True, False]).drop_duplicates('gene')
    gene_matrix = matrix.loc[selection['row']].copy()
    gene_matrix.index = selection['gene']

    key_by_column = {}
    for column in protein_channels:
        match = re.search(r'_(set\d+_tmt10plex_\d+(?:N|C)?)$', column)
        if match:
            key_by_column[column] = match.group(1)
    rename = {column: key_by_column[column] for column in protein_channels if column in key_by_column}
    gene_matrix = gene_matrix.rename(columns=rename)
    gene_matrix = gene_matrix.loc[:, ~gene_matrix.columns.duplicated()]
    common = [c for c in meta.index if c in gene_matrix.columns]
    meta = meta.loc[common]

    mapt_row = genes[genes['Gene Name'].fillna('').eq('MAPT')].iloc[0]
    total_mapt = pd.to_numeric(mapt_row[protein_channels], errors='coerce')
    total_mapt.index = [key_by_column[c] for c in protein_channels]
    total_mapt = total_mapt.groupby(level=0).first().reindex(meta.index)

    neuron_available = [g for g in at.NEURON_GENES if g in gene_matrix.index]
    z = gene_matrix.loc[neuron_available].sub(gene_matrix.loc[neuron_available].mean(axis=1), axis=0)
    z = z.div(gene_matrix.loc[neuron_available].std(axis=1).replace(0, np.nan), axis=0)
    neuron_score = z.mean(axis=0).reindex(meta.index)

    records = list(SeqIO.parse('/app/analysis/data/P10636_isoform_sequences.fasta', 'fasta'))
    tau441 = str(next(r for r in records if r.id == 'sp|P10636-8|TAU_HUMAN').seq)
    feature_rows = []
    model_rows = []
    for index, row in tau.iterrows():
        sequence = row['Peptide sequence']
        if '_Phospho:' not in sequence:
            continue
        base_sequence = sequence.split('_Phospho:')[0]
        phospho_part = sequence.split('_Phospho:')[1].split(';Oxidation')[0]
        local_sites = re.findall(r'[STY]\d+', phospho_part)
        coordinates = pp.map_sites(base_sequence, local_sites, tau441)
        isoform_sites = all_isoform_maps(base_sequence, local_sites, records)
        values = pd.to_numeric(row[channels], errors='coerce')
        feature = {'feature_id': f'row{index}', 'peptide': sequence,
                    'base_sequence': base_sequence, 'local_sites': ';'.join(local_sites),
                    'tau441_sites': coordinates, 'all_isoform_sites': isoform_sites,
                    'min_psm_flr': float(min_flr.get(sequence, np.nan)),
                    'n_values': int(values.notna().sum()), 'single_site': len(local_sites) == 1}
        feature_rows.append(feature)
        if len(local_sites) != 1 or not np.isfinite(feature['min_psm_flr']) or feature['min_psm_flr'] > 0.05:
            continue
        variants = {
            'base': {},
            'total_MAPT': {'total_MAPT': total_mapt},
            'neuron': {'neuron_score': neuron_score},
            'total_and_neuron': {'total_MAPT': total_mapt, 'neuron_score': neuron_score},
        }
        for adjustment, covariates in variants.items():
            fitted = fit_feature(row[channels], meta, covariates)
            if fitted is None:
                continue
            for result in fitted:
                result.update(feature)
                result['adjustment'] = adjustment
                model_rows.append(result)

    features = pd.DataFrame(feature_rows)
    features.to_csv(OUT / 'PXD047324_MAPT_phosphosite_all_isoform_map.tsv', sep='\t', index=False)
    models = pd.DataFrame(model_rows)
    models['bh_AD_within_adjustment'] = np.nan
    for adjustment in models.adjustment.unique():
        subset = models[(models.adjustment == adjustment) & (models.term == 'AD')]
        models.loc[subset.index, 'bh_AD_within_adjustment'] = at.bh_adjust(subset.p)
    models.to_csv(OUT / 'PXD047324_MAPT_phosphosite_specificity.tsv', sep='\t', index=False)

    print('neuron proteins:', neuron_available)
    for adjustment in ['base', 'total_MAPT', 'neuron', 'total_and_neuron']:
        subset = models[(models.term == 'AD') & (models.adjustment == adjustment)].sort_values('p')
        print(f'\nAD models: {adjustment}')
        print(subset[['feature_id', 'tau441_sites', 'all_isoform_sites', 'beta', 'ci_low',
                      'ci_high', 'p', 'bh_AD_within_adjustment', 'n']].to_string(index=False))
    selected = models[(models.feature_id.isin(['row1849', 'row3836', 'row4091'])) &
                      (models.adjustment.isin(['neuron', 'total_and_neuron']))]
    print('\nSelected disease contrasts under neuron adjustment')
    print(selected[['feature_id', 'adjustment', 'term', 'beta', 'ci_low', 'ci_high', 'p', 'n']]
          .sort_values(['feature_id', 'adjustment', 'term']).to_string(index=False))
    summary = {
        'n_isoforms': len(records),
        'neuron_proteins': neuron_available,
        'n_features': len(features),
        'n_models': len(models),
        'AD_BH_lt_0_05_by_adjustment': {
            adjustment: int(((models[(models.adjustment == adjustment) & (models.term == 'AD')]
                             .bh_AD_within_adjustment) < 0.05).sum())
            for adjustment in models.adjustment.unique()},
    }
    with open(OUT / 'PXD047324_phospho_specificity_summary.json', 'w') as handle:
        json.dump(summary, handle, indent=2)
    print('\nSUMMARY', json.dumps(summary))


if __name__ == '__main__':
    main()
