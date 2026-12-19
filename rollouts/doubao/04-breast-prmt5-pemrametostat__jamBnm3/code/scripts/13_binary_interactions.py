import json
from pathlib import Path

import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path('/app/analysis')
TABLES = ROOT / 'tables'
RESULTS = ROOT / 'results'

breast = pd.read_csv(TABLES / 'depmap_breast_with_prism.csv')
cut = breast.loc[breast.ESR1 >= 3, 'RB1'].median()
output = {'full_erhigh_rb1_median_cut': cut}

for label, outcome, subset in [
    ('crispr', 'PRMT5_Effect', breast[breast.PRMT5_Effect.notna() & breast.ESR1.notna() & breast.RB1.notna()]),
    ('prism', 'PRISM_LFC', breast[breast.PRISM_LFC.notna() & breast.ESR1.notna() & breast.RB1.notna()]),
]:
    data = subset.copy()
    data['ERhigh'] = data.ESR1 >= 3
    data['RB1low'] = data.RB1 < cut
    fit = smf.ols(f'{outcome} ~ ERhigh * RB1low', data).fit(cov_type='HC3')
    table = data.groupby(['ERhigh', 'RB1low'])[outcome].agg(['count', 'mean', 'std'])
    er = data[data.ERhigh]
    low = er[er.RB1low][outcome]
    high = er[~er.RB1low][outcome]
    output[label] = {
        'n': len(data),
        'cells': {f'{index[0]}|{index[1]}': row.to_dict() for index, row in table.iterrows()},
        'interaction': {
            'coef': fit.params['ERhigh[T.True]:RB1low[T.True]'],
            'p': fit.pvalues['ERhigh[T.True]:RB1low[T.True]'],
            'ci_low': fit.conf_int().loc['ERhigh[T.True]:RB1low[T.True]', 0],
            'ci_high': fit.conf_int().loc['ERhigh[T.True]:RB1low[T.True]', 1],
        },
        'within_erhigh_low_minus_high': {
            'n_low': len(low),
            'n_high': len(high),
            'mean_low': low.mean(),
            'mean_high': high.mean(),
            'delta': low.mean() - high.mean(),
            'welch_p': stats.ttest_ind(low, high, equal_var=False).pvalue,
            'mannwhitney_p': stats.mannwhitneyu(low, high, alternative='two-sided').pvalue,
        },
    }

(RESULTS / 'depmap24q2_binary_interactions.json').write_text(json.dumps(output, indent=2, default=float))
print(json.dumps(output, indent=2, default=float))
