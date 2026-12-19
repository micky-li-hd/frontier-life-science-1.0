import json
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path('/app/analysis')
counts = pd.read_csv(ROOT / 'results/xenium_pseudobulk_counts.csv')
samples = pd.read_csv(ROOT / 'results/xenium_sample_qc.csv')
cell_totals = pd.read_csv(ROOT / 'results/xenium_celltype_totals.csv')
counts = counts[counts['celltype'] != 'ALL_QC']
rows = []
for (cell_type, gene), frame in counts.groupby(['celltype', 'gene']):
    if gene not in ['IFITM3', 'OAS3']:
        continue
    complete = samples[['donor', 'stage', 'slide', 'late_group']].merge(
        frame[['donor', 'counts', 'umis', 'n_cells'] if 'n_cells' in frame.columns else ['donor', 'counts', 'umis']],
        on='donor', how='left', validate='one_to_one')
    complete['counts'] = complete['counts'].fillna(0)
    complete['umis'] = complete['umis'].fillna(0)
    complete['high'] = (complete['late_group'] == 'high').astype(int)
    total_counts = complete['counts'].sum()
    if total_counts < 20 or (complete['umis'] > 0).sum() < 8:
        continue
    complete['log_cpm'] = np.log2((complete['counts'] + 0.5) / (complete['umis'] + 1) * 1e6)
    fit = smf.ols('log_cpm ~ high + C(slide)', data=complete).fit(cov_type='HC3')
    confidence = fit.conf_int().loc['high']
    rows.append({'celltype': cell_type, 'gene': gene, 'total_counts': int(total_counts),
                 'donors_with_umis': int((complete['umis'] > 0).sum()),
                 'effect_log2CPM': fit.params['high'], 'ci_low': confidence[0],
                 'ci_high': confidence[1], 'p_hc3': fit.pvalues['high']})
result = pd.DataFrame(rows).sort_values(['gene', 'p_hc3'])
result['p_bh_within_gene'] = result.groupby('gene')['p_hc3'].transform(lambda values: stats.false_discovery_control(values, method='bh'))
result.to_csv(ROOT / 'results/xenium_celltype_ifn_tests.csv', index=False)
print(result.to_string(index=False))

composition = cell_totals.merge(samples[['donor', 'late_group']], on='donor')
composition['fraction'] = composition['n_cells'] / composition.groupby('donor')['n_cells'].transform('sum')
print('\nCell-type fractions by group (mean)')
print(composition.groupby(['celltype', 'late_group'])['fraction'].mean().unstack().to_string())
fraction_tests = []
for cell_type, frame in composition.groupby('celltype'):
    wide = samples[['donor', 'slide', 'late_group']].merge(frame[['donor', 'fraction']], on='donor', how='left')
    wide['fraction'] = wide['fraction'].fillna(0)
    wide['high'] = (wide['late_group'] == 'high').astype(int)
    wide['logit_fraction'] = np.log((wide['fraction'] + 0.001) / (1 - wide['fraction'] + 0.001))
    fit = smf.ols('logit_fraction ~ high + C(slide)', data=wide).fit(cov_type='HC3')
    fraction_tests.append({'celltype': cell_type, 'difference_logit': fit.params['high'], 'p': fit.pvalues['high']})
fraction_result = pd.DataFrame(fraction_tests)
fraction_result['p_bh'] = stats.false_discovery_control(fraction_result['p'], method='bh')
fraction_result.to_csv(ROOT / 'results/xenium_composition_tests.csv', index=False)
print('\nComposition tests')
print(fraction_result.sort_values('p').to_string(index=False))
