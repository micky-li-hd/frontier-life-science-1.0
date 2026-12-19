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

OUT = Path('/app/analysis/results')


def channel_metadata(columns):
    sdrf = pd.read_csv('/app/analysis/data/PXD047324.sdrf.tsv', sep='\t', dtype=str)
    sdrf = sdrf[sdrf['comment[data file]'].str.contains('BA24', case=False, na=False)].copy()
    sdrf['set'] = sdrf['comment[data file]'].str.extract(r'(set\d+)')
    lookup = {(r['set'], r['comment[label]']): r for _, r in sdrf.iterrows()}
    records = {}
    for column in columns:
        match = re.match(r'(set\d+)_tmt10plex_(\d+(?:N|C)?)$', column)
        if not match:
            continue
        setting, channel = match.groups()
        row = lookup.get((setting, 'TMT' + channel))
        if row is None or row['characteristics[pooled sample]'] == 'pooled':
            continue
        records[column] = {'set': setting, 'disease': row['characteristics[disease]'],
                           'individual': row['characteristics[individual]']}
    return pd.DataFrame.from_dict(records, orient='index')


def map_sites(base_sequence, local_sites, tau441):
    starts = [m.start() for m in re.finditer(re.escape(base_sequence), tau441)]
    mappings = []
    for start in starts:
        for site in local_sites:
            residue = site[0]
            position = int(site[1:])
            coordinate = start + position
            if 1 <= coordinate <= len(tau441) and tau441[coordinate - 1] == residue:
                mappings.append(f'{residue}{coordinate}')
    return '|'.join(sorted(set(mappings)))


def fit_feature(y, meta, total_mapt, adjust_total):
    frame = meta.copy()
    frame['y'] = pd.to_numeric(y, errors='coerce')
    frame['total_MAPT'] = total_mapt.reindex(frame.index)
    frame = frame[frame['y'].notna()]
    if adjust_total:
        frame = frame[frame['total_MAPT'].notna()]
    counts = frame['disease'].value_counts()
    if len(frame) < 12 or min(counts.get(x, 0) for x in ['Alzheimer disease', 'normal', 'Parkinson disease', 'Lewy body dementia']) < 2:
        return None
    disease = pd.get_dummies(frame['disease'], prefix='disease', dtype=float)
    setting = pd.get_dummies(frame['set'], prefix='set', drop_first=True, dtype=float)
    x = pd.concat([disease, setting], axis=1)
    x.insert(0, 'intercept', 1.0)
    x = x.drop(columns=['disease_normal']).rename(columns={
        'disease_Alzheimer disease': 'AD', 'disease_Lewy body dementia': 'DLB',
        'disease_Parkinson disease': 'PD'})
    if adjust_total:
        x['total_MAPT'] = frame['total_MAPT']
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
        rows.append({'term': f'{left}_minus_{right}', 'beta': float(np.asarray(contrast.effect).ravel()[0]),
                     'ci_low': float(ci[0, 0]), 'ci_high': float(ci[0, 1]),
                     'p': float(np.asarray(contrast.pvalue).ravel()[0]), 'n': len(frame)})
    for row in rows:
        row.update({f'n_{disease}': int(counts.get(disease, 0)) for disease in counts.index})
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
    meta = channel_metadata(channels)
    channels = [c for c in channels if c in meta.index]
    meta = meta.loc[channels]

    genes = pd.read_csv('/app/analysis/data/PXD047324/ba24_partial/Erika_BA24_searches_Uniprot202004_DeqMS_phospho_v2-3_20200929_11.54/genes_table.txt', sep='\t', low_memory=False)
    mapt_protein = genes[genes['Gene Name'].fillna('').eq('MAPT')].iloc[0]
    protein_channels = [c for c in genes.columns if re.search(r'_set\d+_tmt10plex_\d+(?:N|C)?$', c)]
    total_records = {}
    for column in protein_channels:
        match = re.search(r'_(set\d+)_tmt10plex_(\d+(?:N|C)?)$', column)
        if not match:
            continue
        setting, channel = match.groups()
        key = f'{setting}_tmt10plex_{channel}'
        if key in meta.index:
            total_records[key] = pd.to_numeric(mapt_protein[column], errors='coerce')
    total_mapt = pd.Series(total_records)

    tau441 = str(next(r for r in SeqIO.parse('/app/analysis/data/P10636_isoform_sequences.fasta', 'fasta') if r.id == 'sp|P10636-8|TAU_HUMAN').seq)
    feature_rows = []
    model_rows = []
    for index, row in tau.iterrows():
        sequence = row['Peptide sequence']
        if '_Phospho:' not in sequence:
            continue
        base_sequence = sequence.split('_Phospho:')[0]
        modification = sequence.split('_Phospho:')[1]
        phospho_part = modification.split(';Oxidation')[0]
        local_sites = re.findall(r'[STY]\d+', phospho_part)
        coordinates = map_sites(base_sequence, local_sites, tau441)
        values = pd.to_numeric(row[channels], errors='coerce')
        feature = {'feature_id': f'row{index}', 'peptide': sequence, 'base_sequence': base_sequence,
                   'local_sites': ';'.join(local_sites), 'tau441_sites': coordinates,
                   'min_psm_flr': float(min_flr.get(sequence, np.nan)),
                   'n_values': int(values.notna().sum()), 'single_site': len(local_sites) == 1}
        feature_rows.append(feature)
        if len(local_sites) != 1 or not np.isfinite(feature['min_psm_flr']) or feature['min_psm_flr'] > 0.05:
            continue
        for adjust_total in [False, True]:
            fitted = fit_feature(row[channels], meta, total_mapt, adjust_total)
            if fitted is None:
                continue
            for result in fitted:
                result.update(feature)
                result['adjust_total_MAPT'] = adjust_total
                model_rows.append(result)
    features = pd.DataFrame(feature_rows)
    features.to_csv(OUT / 'PXD047324_MAPT_phosphosite_features_mapped.tsv', sep='\t', index=False)
    models = pd.DataFrame(model_rows)
    if len(models):
        models['bh_AD_within_model'] = np.nan
        for adjusted in models['adjust_total_MAPT'].unique():
            subset = models[(models.adjust_total_MAPT == adjusted) & (models.term == 'AD')]
            q = at.bh_adjust(subset['p'])
            models.loc[subset.index, 'bh_AD_within_model'] = q
        models.to_csv(OUT / 'PXD047324_MAPT_phosphosite_models.tsv', sep='\t', index=False)
        ad = models[(models.term == 'AD') & (~models.adjust_total_MAPT)].sort_values('p')
        print('tested unadjusted features', len(ad))
        print(ad[['feature_id', 'tau441_sites', 'peptide', 'beta', 'ci_low', 'ci_high', 'p', 'bh_AD_within_model', 'n']].to_string(index=False))
        print('\nTotal-MAPT-adjusted AD')
        ad2 = models[(models.term == 'AD') & (models.adjust_total_MAPT)].sort_values('p')
        print(ad2[['feature_id', 'tau441_sites', 'beta', 'ci_low', 'ci_high', 'p', 'n']].to_string(index=False))
        summary = {'n_tau_rows': len(tau), 'n_features_audited': len(features),
                   'n_single_site_confirmed_tested_unadjusted': len(ad),
                   'min_AD_p_unadjusted': float(ad.p.min()),
                   'min_AD_BH_unadjusted': float(ad.bh_AD_within_model.min()),
                   'n_AD_BH_lt_0_05_unadjusted': int((ad.bh_AD_within_model < 0.05).sum()),
                   'n_total_adjusted_features': len(ad2),
                   'min_AD_p_total_adjusted': float(ad2.p.min()) if len(ad2) else None}
    else:
        summary = {'n_tau_rows': len(tau), 'error': 'no testable features'}
    with open(OUT / 'PXD047324_MAPT_phosphosite_summary.json', 'w') as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
