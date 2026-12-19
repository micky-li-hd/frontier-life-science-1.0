import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path('/app/analysis')
data = pd.read_csv(ROOT / 'results/xenium_donor_ifn.csv')
data['male'] = (data['sex'] == 'male').astype(int)
outcomes = ['IFITM3', 'OAS3', 'ifn_score', 'STAT3', 'TBK1', 'B2M']
counts = pd.read_csv(ROOT / 'results/xenium_pseudobulk_counts.csv')
stat3 = counts[(counts.celltype == 'ALL_QC') & counts.gene.isin(['STAT3', 'TBK1', 'B2M'])].copy()
stat3['value'] = np.log2((stat3['counts'] + 0.5) / (stat3['umis'] + 1) * 1e6)
for gene in ['STAT3', 'TBK1', 'B2M']:
    wide = stat3[stat3.gene == gene][['donor', 'value']].rename(columns={'value': gene})
    data = data.merge(wide, on='donor', how='left', validate='one_to_one')

rows = []
for outcome in outcomes:
    base = data.dropna(subset=[outcome]).copy()
    fit = smf.ols(f'{outcome} ~ high + C(slide)', data=base).fit(cov_type='HC3')
    ci = fit.conf_int().loc['high']
    row = {'outcome': outcome, 'n': len(base), 'effect': fit.params['high'],
           'ci_low': ci[0], 'ci_high': ci[1], 'p_hc3': fit.pvalues['high']}
    trend = smf.ols(f'{outcome} ~ stage + C(slide)', data=base).fit(cov_type='HC3')
    trend_ci = trend.conf_int().loc['stage']
    row.update({'stage_slope': trend.params['stage'], 'stage_slope_ci_low': trend_ci[0],
                'stage_slope_ci_high': trend_ci[1], 'stage_slope_p': trend.pvalues['stage']})
    categorical = smf.ols(f'{outcome} ~ C(stage) + C(slide)', data=base).fit(cov_type='HC3')
    for stage in [2, 3]:
        key = f'C(stage)[T.{stage}]'
        ci2 = categorical.conf_int().loc[key]
        row.update({f'stage{stage}_effect': categorical.params[key],
                    f'stage{stage}_p': categorical.pvalues[key],
                    f'stage{stage}_ci_low': ci2[0], f'stage{stage}_ci_high': ci2[1]})
    adjusted = base.dropna(subset=['age']).copy()
    agefit = smf.ols(f'{outcome} ~ high + C(slide) + age + male', data=adjusted).fit(cov_type='HC3')
    ageci = agefit.conf_int().loc['high']
    row.update({'age_sex_n': len(adjusted), 'age_sex_effect': agefit.params['high'],
                'age_sex_ci_low': ageci[0], 'age_sex_ci_high': ageci[1],
                'age_sex_p': agefit.pvalues['high']})

    # Exact within-slide label permutation: each slide has two stage-0 and two high donors.
    # For each choice of two high-labeled wells, calculate high mean minus control mean.
    observed_diffs = []
    pattern_diffs = []
    for slide, frame in base.groupby('slide'):
        values = frame[outcome].to_numpy()
        high = frame['high'].to_numpy()
        observed_diffs.append(values[high == 1].mean() - values[high == 0].mean())
        slide_patterns = []
        for high_positions in itertools.combinations(range(4), 2):
            mask = np.zeros(4, dtype=bool)
            mask[list(high_positions)] = True
            slide_patterns.append(values[mask].mean() - values[~mask].mean())
        pattern_diffs.append(slide_patterns)
    observed = float(np.mean(observed_diffs))
    total = 0
    extreme = 0
    for combination in itertools.product(*pattern_diffs):
        total += 1
        value = float(np.mean(combination))
        if abs(value) >= abs(observed) - 1e-12:
            extreme += 1
    row.update({'observed_mean_within_slide_difference': observed,
                'permutation_assignments': total, 'permutation_extreme': extreme,
                'permutation_p': extreme / total,
                'permutation_p_plus1': (extreme + 1) / (total + 1)})
    rows.append(row)

result = pd.DataFrame(rows)
result['p_bh_across_6_pathway_features_from_hc3'] = stats.false_discovery_control(
    result['p_hc3'], method='bh')
result['p_bh_across_6_pathway_features_from_permutation'] = stats.false_discovery_control(
    result['permutation_p_plus1'], method='bh')
result.to_csv(ROOT / 'results/xenium_final_sensitivity.csv', index=False)
cols = ['outcome', 'effect', 'ci_low', 'ci_high', 'p_hc3', 'permutation_p',
        'stage2_effect', 'stage2_p', 'stage3_effect', 'stage3_p',
        'stage_slope', 'stage_slope_p', 'age_sex_n', 'age_sex_effect', 'age_sex_p']
print(result[cols].to_string(index=False, float_format=lambda x: f'{x:.6g}'))

screen = pd.read_csv(ROOT / 'results/xenium_all_gene_screen.csv')
print('\nPanel-wide multiplicity for available IFN-related features')
print(screen[screen.gene.isin(outcomes)].sort_values('p_hc3').to_string(index=False))

print('\nUnadjusted donor means by stage')
print(data.groupby('stage')[outcomes].agg(['count', 'mean']).to_string(float_format=lambda x: f'{x:.4f}'))
