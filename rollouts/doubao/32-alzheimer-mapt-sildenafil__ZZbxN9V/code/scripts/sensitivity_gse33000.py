import json
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm
from patsy import dmatrix
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, '/app/analysis/scripts')
import analyze_transcriptomics as a


def matched_design(meta, pairs, disease):
    selected = []
    pair_ids = []
    for number, (disease_id, control_id) in enumerate(pairs):
        selected.extend([disease_id, control_id])
        pair_ids.extend([f'pair{number}', f'pair{number}'])
    subset = meta.loc[selected].copy()
    subset['pair'] = pair_ids
    design = pd.get_dummies(subset['pair'], prefix='pair', drop_first=True, dtype=float)
    design.insert(0, 'intercept', 1.0)
    design.insert(1, 'DISEASE', (subset['disease'] == disease).astype(float).to_numpy())
    design['age_z'] = (subset['age'] - subset['age'].mean()) / subset['age'].std()
    return subset, design


def main():
    raw, symbols, raw_meta = a.load_gse33000()
    genes, selection = a.probe_to_gene(raw, symbols)
    meta = a.metadata_frame(raw_meta, 'GSE33000')
    genes, meta = a.aligned_data(genes, meta)
    raw = raw[meta.index]
    genes.to_csv(a.OUT / 'GSE33000_gene_log2.tsv', sep='\t')
    meta.to_csv(a.OUT / 'GSE33000_sample_metadata.tsv', sep='\t')
    score, used = a.neuron_scores(genes, a.NEURON_GENES)
    base = a.design_matrix(meta, neuron=score)
    print('age distributions')
    print(meta.groupby('disease')['age'].describe().to_string())
    print('SNAP25 expression', genes.loc['SNAP25'].describe().to_dict() if 'SNAP25' in genes.index else 'absent')
    print('SNAP25 selected probes', selection[selection.symbol == 'SNAP25'].to_string(index=False))

    spline = np.asarray(dmatrix('bs(age, df=4, degree=3) - 1', {'age': meta['age']}, return_type='dataframe'))[:, 1:]
    spline_columns = [f'age_spline_{i}' for i in range(spline.shape[1])]
    spline_design = base.drop(columns=['age_z']).copy()
    for index, column in enumerate(spline_columns):
        spline_design[column] = spline[:, index]
    assert np.linalg.matrix_rank(spline_design) == spline_design.shape[1]
    spline_genome = a.vector_ols(genes, spline_design)
    spline_genome.to_csv(a.OUT / 'GSE33000_spline_transcriptome_models.tsv', sep='\t')
    spline_rows = []
    for gene in ['MAPT', 'SYT1', 'NEFL']:
        fit = sm.OLS(genes.loc[gene], spline_design).fit(cov_type='HC3')
        for term in ['AD', 'HD']:
            ci = fit.conf_int().loc[term]
            spline_rows.append({'gene': gene, 'term': term, 'beta': fit.params[term],
                                'ci_low': ci[0], 'ci_high': ci[1], 'p': fit.pvalues[term]})
    spline_candidates = pd.DataFrame(spline_rows)
    spline_candidates.to_csv(a.OUT / 'GSE33000_spline_candidates.tsv', sep='\t', index=False)
    print('\nSpline candidates')
    print(spline_candidates.to_string(index=False))
    print('MAPT spline genome', spline_genome.loc['MAPT', ['beta_AD', 'p_AD', 'bh_AD', 'beta_HD', 'p_HD', 'bh_HD']].to_dict())

    mapping = pd.read_csv(a.DATA / 'A-GEOD-4372_gene_map.tsv', sep='\t', dtype=str)
    accession = mapping.drop_duplicates('Reporter Name').set_index('Reporter Name')['Reporter Database Entry [genbank]']
    mapt_probes = selection[selection.symbol == 'MAPT'].copy()
    mapt_probes['accession'] = mapt_probes['probe'].map(accession)
    probe_rows = []
    for _, probe_row in mapt_probes.iterrows():
        fit = sm.OLS(raw.loc[probe_row['probe']], base).fit(cov_type='HC3')
        for term in ['AD', 'HD']:
            ci = fit.conf_int().loc[term]
            probe_rows.append({'probe': probe_row['probe'], 'accession': probe_row['accession'],
                               'term': term, 'beta': fit.params[term], 'ci_low': ci[0],
                               'ci_high': ci[1], 'p': fit.pvalues[term]})
    probe_effects = pd.DataFrame(probe_rows)
    probe_effects.to_csv(a.OUT / 'GSE33000_MAPT_all_probes.tsv', sep='\t', index=False)
    print('\nMAPT probes')
    print(probe_effects.to_string(index=False))

    matched_rows = []
    matching_summary = {}
    for disease in ["Alzheimer's disease", "Huntington's disease"]:
        disease_ids = meta.index[meta['disease'] == disease].tolist()
        control_ids = meta.index[meta['disease'] == 'non-demented'].tolist()
        disease_age = meta.loc[disease_ids, 'age'].to_numpy()
        control_age = meta.loc[control_ids, 'age'].to_numpy()
        disease_sex = meta.loc[disease_ids, 'sex'].to_numpy()
        control_sex = meta.loc[control_ids, 'sex'].to_numpy()
        cost = np.abs(disease_age[:, None] - control_age[None, :])
        invalid = (cost > 5) | (disease_sex[:, None] != control_sex[None, :])
        cost = cost + invalid * 1e6
        row_index, column_index = linear_sum_assignment(cost)
        pairs = []
        for i, j in zip(row_index, column_index):
            if not invalid[i, j]:
                pairs.append((disease_ids[i], control_ids[j]))
        subset, pair_design = matched_design(meta, pairs, disease)
        pair_score, _ = a.neuron_scores(genes[subset.index], [g for g in a.NEURON_GENES if g != 'MAPT'])
        for adjusted in [False, True]:
            design = pair_design.copy()
            if adjusted:
                design['neuron_score'] = pair_score.loc[subset.index]
            for gene in ['MAPT', 'SYT1', 'NEFL']:
                fit = sm.OLS(genes.loc[gene, subset.index], design).fit(cov_type='HC3')
                ci = fit.conf_int().loc['DISEASE']
                matched_rows.append({'disease': disease, 'gene': gene, 'adjusted_neuron': adjusted,
                                     'beta': fit.params['DISEASE'], 'ci_low': ci[0], 'ci_high': ci[1],
                                     'p': fit.pvalues['DISEASE'], 'n': len(subset), 'pairs': len(pairs)})
        matching_summary[disease] = {
            'pairs': len(pairs),
            'disease_age_mean': float(meta.loc[[x[0] for x in pairs], 'age'].mean()),
            'control_age_mean': float(meta.loc[[x[1] for x in pairs], 'age'].mean()),
            'disease_male_fraction': float((meta.loc[[x[0] for x in pairs], 'sex'] == 'male').mean()),
            'control_male_fraction': float((meta.loc[[x[1] for x in pairs], 'sex'] == 'male').mean()),
        }
    matched = pd.DataFrame(matched_rows)
    matched.to_csv(a.OUT / 'GSE33000_age_sex_matched.tsv', sep='\t', index=False)
    print('\nMatching summary', json.dumps(matching_summary, indent=2))
    print(matched[(matched.gene == 'MAPT')].to_string(index=False))
    with open(a.OUT / 'GSE33000_sensitivity_summary.json', 'w') as handle:
        json.dump({'matching': matching_summary}, handle, indent=2)


if __name__ == '__main__':
    main()
