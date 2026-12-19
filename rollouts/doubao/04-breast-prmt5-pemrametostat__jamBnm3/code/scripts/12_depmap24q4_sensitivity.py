import csv
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ROOT = Path('/app/analysis')
DATA = ROOT / 'data/depmap24q4'
TABLES = ROOT / 'tables'
RESULTS = ROOT / 'results'


def read_selected(path, patterns):
    with path.open(newline='') as handle:
        header = next(csv.reader(handle))
    selected = [column for column in header[1:] if any(re.match(pattern, column) for pattern in patterns)]
    indices = [0] + [header.index(column) for column in selected]
    frame = pd.read_csv(path, usecols=indices)
    return frame.rename(columns={frame.columns[0]: 'ModelID'})


expression = read_selected(
    DATA / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv',
    [r'ESR1 ', r'RB1 ', r'PRMT5 ', r'MTAP ', r'MKI67 '],
)
expression = expression.rename(columns={
    column: column.split(' (')[0] for column in expression.columns if column != 'ModelID'
})
effect = read_selected(DATA / 'CRISPRGeneEffect.csv', [r'PRMT5 '])
effect = effect.rename(columns={[column for column in effect if column.startswith('PRMT5')][0]: 'PRMT5_Effect'})
mutation = read_selected(DATA / 'OmicsSomaticMutationsMatrixDamaging.csv', [r'RB1 '])
mutation = mutation.rename(columns={[column for column in mutation if column.startswith('RB1')][0]: 'RB1_mut'})
model = pd.read_csv(DATA / 'Model.csv')
breast = model[
    (model.OncotreeLineage == 'Breast')
    & (model.OncotreePrimaryDisease != 'Non-Cancerous')
][['ModelID', 'CellLineName', 'OncotreeSubtype']].copy()
breast = breast.merge(expression, on='ModelID', how='left')
breast = breast.merge(effect, on='ModelID', how='left')
breast = breast.merge(mutation, on='ModelID', how='left')

profiles = pd.read_csv(DATA / 'OmicsProfiles.csv')
profiles = profiles[profiles.Datatype.isin(['wgs', 'wes'])].copy()
profiles['rank'] = profiles.Datatype.map({'wgs': 0, 'wes': 1})
profiles = profiles.sort_values(['ModelID', 'rank', 'ProfileID']).drop_duplicates('ModelID', keep='first')
segments = pd.read_csv(DATA / 'OmicsCNSegmentsProfile.csv')
segments = segments.merge(profiles[['ProfileID', 'ModelID']], on='ProfileID', how='inner')
rb1_start = 48303751
rb1_end = 48481890
rb1_segments = segments[
    (segments.Chromosome.astype(str) == '13')
    & (segments.End >= rb1_start)
    & (segments.Start <= rb1_end)
].copy()
rb1_segments['overlap'] = (
    np.minimum(rb1_segments.End, rb1_end) - np.maximum(rb1_segments.Start, rb1_start) + 1
)
rb1_segments = rb1_segments[rb1_segments.overlap > 0]
rb1_cn = rb1_segments.groupby('ModelID').apply(
    lambda frame: pd.Series({
        'RB1_cn_weighted': np.average(frame.SegmentMean, weights=frame.overlap),
        'RB1_cn_min': frame.SegmentMean.min(),
        'RB1_any_relative_loss': bool((frame.Status == '-').any()),
    }),
    include_groups=False,
).reset_index()
breast = breast.merge(rb1_cn, on='ModelID', how='left')
breast['RB1_strict_loss'] = (breast.RB1_mut >= 1) | (breast.RB1_cn_min <= 0.20)
breast['ERhigh'] = breast.ESR1 >= 3.0
breast.to_csv(TABLES / 'depmap24q4_breast_integrated.csv', index=False)

all_effect = effect.merge(model[['ModelID', 'OncotreeLineage']], on='ModelID', how='left')
analyzed = breast[breast.PRMT5_Effect.notna() & breast.ESR1.notna() & breast.RB1.notna()].copy()
er = analyzed[analyzed.ERhigh].copy()
full_er_cut = breast.loc[breast.ERhigh & breast.RB1.notna(), 'RB1'].median()
screened_er_cut = er.RB1.median()


def group_stats(data, low_mask):
    case = data.loc[low_mask, 'PRMT5_Effect']
    control = data.loc[~low_mask, 'PRMT5_Effect']
    return {
        'n_case': len(case),
        'n_control': len(control),
        'case_mean': case.mean(),
        'control_mean': control.mean(),
        'delta_case_minus_control': case.mean() - control.mean(),
        'welch_p': stats.ttest_ind(case, control, equal_var=False).pvalue,
        'mannwhitney_p': stats.mannwhitneyu(case, control, alternative='two-sided').pvalue,
    }


result = {
    'release': 'DepMap 24Q4 Public',
    'n_all_prmt5_effect': int(effect.PRMT5_Effect.notna().sum()),
    'all_prmt5_effect_median': effect.PRMT5_Effect.median(),
    'breast_models': len(breast),
    'breast_prmt5_effect': int(breast.PRMT5_Effect.notna().sum()),
    'breast_prmt5_effect_median': breast.PRMT5_Effect.median(),
    'analyzed_esr1_rb1_effect': len(analyzed),
    'erhigh_expression': int(breast.ERhigh.sum()),
    'erhigh_with_effect': len(er),
    'strict_loss_all_breast': int(breast.RB1_strict_loss.sum()),
    'strict_loss_erhigh_expression': int((breast.ERhigh & breast.RB1_strict_loss).sum()),
    'strict_loss_analyzed': int(analyzed.RB1_strict_loss.sum()),
    'strict_loss_erhigh_analyzed': int(er.RB1_strict_loss.sum()),
    'full_erhigh_rb1_median_cut': full_er_cut,
    'screened_erhigh_rb1_median_cut': screened_er_cut,
    'erhigh_full_cohort_median_split': group_stats(er, er.RB1 < full_er_cut),
    'erhigh_screened_cohort_median_split': group_stats(er, er.RB1 < screened_er_cut),
    'erhigh_any_relative_loss': group_stats(er, er.RB1_any_relative_loss.fillna(False).astype(bool)),
    'all_breast_strict_loss': group_stats(analyzed, analyzed.RB1_strict_loss),
    'strict_loss_rows': breast.loc[breast.RB1_strict_loss, [
        'CellLineName', 'ESR1', 'RB1', 'RB1_mut', 'RB1_cn_min', 'PRMT5_Effect'
    ]].to_dict('records'),
    'erhigh_rows': breast.loc[breast.ERhigh, [
        'CellLineName', 'ESR1', 'RB1', 'RB1_mut', 'RB1_cn_min', 'PRMT5_Effect'
    ]].sort_values('ESR1', ascending=False).to_dict('records'),
}
for name, formula, data in [
    ('continuous_interaction', 'PRMT5_Effect ~ ESR1 * RB1', analyzed),
    ('binary_full_cut_interaction', 'PRMT5_Effect ~ ERhigh * RB1low', analyzed.assign(
        RB1low=analyzed.RB1 < full_er_cut
    )),
    ('erhigh_continuous_rb1', 'PRMT5_Effect ~ RB1', er),
]:
    fit = smf.ols(formula, data=data).fit(cov_type='HC3')
    result[name] = {
        'n': int(fit.nobs),
        'r2': fit.rsquared,
        'terms': [
            {'term': term, 'coef': fit.params[term], 'p': fit.pvalues[term]}
            for term in fit.params.index
        ],
    }

old = pd.read_csv(TABLES / 'depmap_breast_integrated_final.csv')
comparison = old[['ModelID', 'CellLineName', 'PRMT5_Effect']].merge(
    breast[['ModelID', 'PRMT5_Effect']], on='ModelID', suffixes=('_24q2', '_24q4')
).dropna()
result['overlap_24q2_24q4_n'] = len(comparison)
result['overlap_effect_spearman'] = stats.spearmanr(
    comparison.PRMT5_Effect_24q2, comparison.PRMT5_Effect_24q4
).statistic
result['overlap_effect_median_absolute_change'] = (
    comparison.PRMT5_Effect_24q4 - comparison.PRMT5_Effect_24q2
).abs().median()

(RESULTS / 'depmap24q4_sensitivity.json').write_text(json.dumps(result, indent=2, default=float))
print(json.dumps({key: value for key, value in result.items() if not key.endswith('_rows')}, indent=2, default=float))
print('\nER-high rows')
print(breast.loc[breast.ERhigh, [
    'CellLineName', 'ESR1', 'RB1', 'RB1_mut', 'RB1_cn_min', 'PRMT5_Effect'
]].sort_values('ESR1', ascending=False).to_string(index=False))
