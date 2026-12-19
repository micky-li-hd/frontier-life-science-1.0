import csv
import json
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path('/app/analysis')
MATRIX = ROOT / 'raw/GSE195872_series_matrix.txt'
PROBE_DB = ROOT / 'metadata/clariomdhumantranscriptcluster.db/inst/extdata/clariomdhumantranscriptcluster.sqlite'
GENE_DB = ROOT / 'metadata/org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite'

entrez_ids = {
    'TYK2': '7297', 'JAK1': '3716', 'JAK2': '3717', 'JAK3': '3718',
    'STAT1': '6772', 'STAT2': '6773', 'IRF9': '10379', 'IFITM3': '10410',
    'OAS3': '4940', 'ISG15': '9636', 'IFI6': '2537', 'IFI27': '3429',
    'IFI44L': '10964', 'IFIT1': '3434', 'IFIT2': '3433', 'IFIT3': '3437',
    'OAS1': '4938', 'OAS2': '4939', 'MX1': '4599', 'MX2': '4600',
    'IRF7': '3665', 'BST2': '684', 'RSAD2': '91543', 'CXCL10': '3627',
    'CXCL9': '4283', 'IFNAR1': '3454', 'IFNAR2': '3455'
}
probe_connection = sqlite3.connect(PROBE_DB)
gene_connection = sqlite3.connect(GENE_DB)
probe_to_symbol = {}
for symbol, entrez_id in entrez_ids.items():
    database_symbol = gene_connection.execute(
        'SELECT info.symbol FROM genes genes JOIN gene_info info USING(_id) WHERE genes.gene_id=?',
        (entrez_id,)).fetchone()[0]
    if database_symbol != symbol:
        raise RuntimeError(f'Entrez mismatch {symbol}: {database_symbol}')
    probes = [row[0] for row in probe_connection.execute('SELECT probe_id FROM probes WHERE gene_id=?', (entrez_id,))]
    if len(probes) != 1:
        raise RuntimeError(f'Unexpected probe count for {symbol}: {probes}')
    probe_to_symbol[probes[0]] = symbol

metadata_rows = {}
with MATRIX.open() as handle:
    for line in handle:
        if line.startswith('!series_matrix_table_begin'):
            table_header = next(handle).rstrip('\n').split('\t')
            sample_accessions = [value.strip('"') for value in table_header[1:]]
            break
        if line.startswith('!Sample_title') or line.startswith('!Sample_geo_accession') or line.startswith('!Sample_characteristics_ch1'):
            fields = next(csv.reader([line], delimiter='\t'))
            key = fields[0]
            values = [value.strip('"') for value in fields[1:]]
            if key == '!Sample_title':
                for accession, title in zip(sample_accessions if 'sample_accessions' in locals() else [], []):
                    pass
                metadata_rows['title'] = values
            elif key == '!Sample_geo_accession':
                sample_accessions = values
                metadata_rows['accession'] = values
            else:
                for index, value in enumerate(values):
                    if value.startswith('gender:'):
                        metadata_rows.setdefault('sex', [''] * len(sample_accessions))
                        metadata_rows['sex'][index] = value.split(':', 1)[1].strip()
    expression_rows = []
    for line in handle:
        if line.startswith('!series_matrix_table_end'):
            break
        probe_id, *values = line.rstrip('\n').split('\t')
        probe_id = probe_id.strip('"')
        if probe_id in probe_to_symbol:
            expression_rows.append([probe_to_symbol[probe_id]] + [float(value) for value in values])

if not expression_rows:
    raise RuntimeError('No target probes found')
expression = pd.DataFrame(expression_rows, columns=['symbol'] + sample_accessions).set_index('symbol')
titles = metadata_rows['title']
sexes = metadata_rows['sex']
sample_metadata = pd.DataFrame({'accession': sample_accessions, 'title': titles, 'sex': sexes})
brain = sample_metadata[sample_metadata['title'].str.startswith('Brain_')].copy()
brain['group'] = brain['title'].str.split('_').str[1]
brain['donor'] = brain['title'].str.split('_').str[2]
brain = brain.set_index('accession')
expression_brain = expression[brain.index]
print('Brain group and sex counts')
print(pd.crosstab(brain['group'], brain['sex']).to_string())
print('\nExpression summary')
print(expression_brain.groupby(brain['group'], axis=1).mean().T[['TYK2', 'IFITM3', 'OAS3', 'STAT1']].to_string())

isg_symbols = ['IFITM3', 'OAS3', 'ISG15', 'IFI6', 'IFI27', 'IFI44L', 'IFIT1', 'IFIT2',
               'IFIT3', 'OAS1', 'OAS2', 'MX1', 'MX2', 'IRF7', 'BST2', 'RSAD2', 'CXCL10', 'CXCL9']
machinery_symbols = ['TYK2', 'JAK1', 'JAK2', 'JAK3', 'STAT1', 'STAT2', 'IRF9', 'IFNAR1', 'IFNAR2']
control = brain['group'].eq('Control')
isg_z = expression_brain.loc[isg_symbols].sub(expression_brain.loc[isg_symbols, control].mean(axis=1), axis=0)
isg_z = isg_z.div(expression_brain.loc[isg_symbols, control].std(axis=1).replace(0, np.nan), axis=0)
machinery_z = expression_brain.loc[machinery_symbols].sub(expression_brain.loc[machinery_symbols, control].mean(axis=1), axis=0)
machinery_z = machinery_z.div(expression_brain.loc[machinery_symbols, control].std(axis=1).replace(0, np.nan), axis=0)
scores = pd.DataFrame({'isg_score': isg_z.mean(axis=0), 'machinery_score': machinery_z.mean(axis=0)})
analysis_data = brain.join(expression_brain.T).join(scores)

contrasts = {
    'EOAD_minus_Control': ('EOAD', 'Control'),
    'PSEN1_minus_Control': ('PSEN1', 'Control'),
    'TDP43_minus_Control': ('TDP43', 'Control'),
    'TDP43_minus_Tau': ('TDP43', 'Tau'),
    'TDP43_minus_EOAD': ('TDP43', 'EOAD'),
    'Tau_minus_Control': ('Tau', 'Control')
}
results = []
for contrast_name, (case_group, control_group) in contrasts.items():
    subset = analysis_data[analysis_data['group'].isin([case_group, control_group])].copy()
    subset['case'] = (subset['group'] == case_group).astype(int)
    for outcome in list(entrez_ids) + ['isg_score', 'machinery_score']:
        fit = smf.ols(f'{outcome} ~ case + C(sex)', data=subset).fit(cov_type='HC3')
        confidence = fit.conf_int().loc['case']
        results.append({'contrast': contrast_name, 'outcome': outcome, 'n_case': int(subset['case'].sum()),
                        'n_control': int((1 - subset['case']).sum()), 'difference_log2': fit.params['case'],
                        'ci_low': confidence[0], 'ci_high': confidence[1], 'p_hc3': fit.pvalues['case']})
results_frame = pd.DataFrame(results)
results_frame['p_bh_within_contrast'] = results_frame.groupby('contrast')['p_hc3'].transform(
    lambda values: stats.false_discovery_control(values, method='bh'))
results_frame.to_csv(ROOT / 'results/geo195872_targeted_tests.csv', index=False)
analysis_data.to_csv(ROOT / 'results/geo195872_brain_scores.csv')
expression_brain.to_csv(ROOT / 'results/geo195872_target_expression.csv')
for contrast_name in contrasts:
    print(f'\n### {contrast_name}')
    show = results_frame[(results_frame['contrast'] == contrast_name) &
                         (results_frame['outcome'].isin(['TYK2', 'STAT1', 'IFITM3', 'OAS3', 'isg_score', 'machinery_score']))]
    print(show[['outcome', 'difference_log2', 'ci_low', 'ci_high', 'p_hc3', 'p_bh_within_contrast']].to_string(index=False))
