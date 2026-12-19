#!/usr/bin/env python3
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

DATA = Path('/app/data/depmap')
OUT = Path('/app/analysis/results')
ERBB2 = 'ERBB2 (2064)'


def grouped_stats(frame, group_col, rule, effect_col='ERBB2_effect'):
    known = frame[frame[group_col].notna() & frame[effect_col].notna()].copy()
    high = known.loc[known['_high'], effect_col].to_numpy()
    low = known.loc[~known['_high'], effect_col].to_numpy()
    diff = float(high.mean() - low.mean())
    se = float(np.sqrt(high.var(ddof=1) / len(high) + low.var(ddof=1) / len(low)))
    df = float((high.var(ddof=1) / len(high) + low.var(ddof=1) / len(low)) ** 2 /
               ((high.var(ddof=1) / len(high)) ** 2 / (len(high) - 1) +
                (low.var(ddof=1) / len(low)) ** 2 / (len(low) - 1)))
    tcrit = stats.t.ppf(.975, df)
    boot_rng = np.random.default_rng(17)
    median_diffs = []
    for _ in range(5000):
        median_diffs.append(np.median(boot_rng.choice(high, len(high), replace=True)) -
                            np.median(boot_rng.choice(low, len(low), replace=True)))
    return {
        'rule': rule,
        'n_high': len(high),
        'n_low': len(low),
        'n_unknown_excluded': int(frame[group_col].isna().sum()),
        'high_mean': float(high.mean()),
        'low_mean': float(low.mean()),
        'high_median': float(np.median(high)),
        'low_median': float(np.median(low)),
        'mean_difference_high_minus_low': diff,
        'mean_difference_95ci': [diff - tcrit * se, diff + tcrit * se],
        'median_difference_bootstrap_95ci': [float(np.quantile(median_diffs, .025)), float(np.quantile(median_diffs, .975))],
        'welch_p': float(stats.ttest_ind(high, low, equal_var=False).pvalue),
        'mannwhitney_p': float(stats.mannwhitneyu(high, low).pvalue),
        'fraction_effect_below_minus_0.5_high': float(np.mean(high < -.5)),
        'fraction_effect_below_minus_0.5_low': float(np.mean(low < -.5)),
        'fraction_effect_below_minus_1_high': float(np.mean(high < -1)),
        'fraction_effect_below_minus_1_low': float(np.mean(low < -1)),
    }


def genome_wide_rank(ge, scores):
    ids = ge.index.intersection(scores.dropna().index)
    matrix = ge.loc[ids]
    genes = [c for c in matrix.columns if matrix[c].notna().all() and matrix[c].std() > 0]
    ranked = matrix[genes].rank(axis=0).to_numpy(dtype=float)
    ranked -= ranked.mean(axis=0)
    ranked /= ranked.std(axis=0)
    y = scores.loc[ids].rank().to_numpy(dtype=float)
    y -= y.mean()
    y /= y.std()
    correlation = (ranked.T @ y) / len(ids)
    series = pd.Series(correlation, index=genes).sort_values()
    return {
        'n_models': len(ids),
        'n_genes_tested': len(genes),
        'erbb2_spearman': float(series[ERBB2]),
        'erbb2_rank_most_negative_first': int(list(series.index).index(ERBB2) + 1),
        'top20': [{'gene': gene, 'rho': float(value)} for gene, value in series.head(20).items()],
        'amplicon_gene_rhos': {gene: float(series[gene]) for gene in
                               ['ERBB2 (2064)', 'GRB7 (2886)', 'STARD3 (10948)', 'MIEN1 (84299)',
                                'PGAP3 (93210)', 'MED24 (9862)', 'CDK12 (51755)'] if gene in series.index},
    }


def main():
    models = pd.read_csv(DATA / 'Model.csv').set_index('ModelID')
    expression_all = pd.read_csv(DATA / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv', index_col=0)
    cna_all = pd.read_csv(DATA / 'OmicsAbsoluteCNGene.csv', index_col=0)
    ge = pd.read_csv(DATA / 'CRISPRGeneEffect.csv', index_col=0)
    breast_ids = models.index[models.OncotreeLineage.eq('Breast')]
    ge = ge.loc[ge.index.intersection(breast_ids)]

    expression = expression_all[ERBB2]
    cna = cna_all[ERBB2]
    frame = pd.DataFrame({'ERBB2_effect': ge[ERBB2], 'ERBB2_CN_abs': cna,
                          'ERBB2_expr_log2TPM': expression})
    frame = frame.loc[ge.index]
    frame = frame.join(models[['CellLineName', 'OncotreeLineage', 'LegacyMolecularSubtype']])
    breast = frame[frame.OncotreeLineage.eq('Breast')].copy()
    breast['_high'] = breast.ERBB2_expr_log2TPM >= 8
    expr_group = grouped_stats(breast, 'ERBB2_expr_log2TPM', 'ERBB2_expression>=8_log2TPM')
    breast['_high'] = breast.ERBB2_CN_abs >= 8
    cn_group = grouped_stats(breast, 'ERBB2_CN_abs', 'ERBB2_absolute_CN>=8')

    sensitivity = []
    for score_col, thresholds in [('ERBB2_CN_abs', [6, 8, 10, 15]),
                                  ('ERBB2_expr_log2TPM', [8, 9, 10])]:
        known = breast[['ERBB2_effect', score_col]].dropna()
        for threshold in thresholds:
            high = known.loc[known[score_col] >= threshold, 'ERBB2_effect']
            low = known.loc[known[score_col] < threshold, 'ERBB2_effect']
            sensitivity.append({
                'score': score_col, 'threshold': threshold,
                'n_high': len(high), 'n_low': len(low),
                'high_median_effect': float(high.median()),
                'low_median_effect': float(low.median()),
                'mannwhitney_p': float(stats.mannwhitneyu(high, low).pvalue),
            })

    expr_rank = genome_wide_rank(ge, expression)
    cn_rank = genome_wide_rank(ge, np.log2(cna + 1))

    rho_expr, p_expr = stats.spearmanr(
        breast[['ERBB2_expr_log2TPM', 'ERBB2_effect']].dropna().ERBB2_expr_log2TPM,
        breast[['ERBB2_expr_log2TPM', 'ERBB2_effect']].dropna().ERBB2_effect)
    rho_cn, p_cn = stats.spearmanr(
        breast[['ERBB2_CN_abs', 'ERBB2_effect']].dropna().ERBB2_CN_abs,
        breast[['ERBB2_CN_abs', 'ERBB2_effect']].dropna().ERBB2_effect)

    common = pd.read_csv(DATA / 'AchillesCommonEssentialControls.csv').Gene.tolist()
    nonessential = pd.read_csv(DATA / 'AchillesNonessentialControls.csv').Gene.tolist()
    common = [g for g in common if g in ge.columns]
    nonessential = [g for g in nonessential if g in ge.columns]
    breast['common_essential_median'] = ge[common].median(axis=1).reindex(breast.index)
    breast['nonessential_median'] = ge[nonessential].median(axis=1).reindex(breast.index)
    control_summary = {}
    for label, mask in [('ERBB2_expression_high', breast.ERBB2_expr_log2TPM >= 8),
                        ('ERBB2_expression_low', breast.ERBB2_expr_log2TPM < 8)]:
        group = breast[mask]
        control_summary[label] = {
            'n': int(len(group)),
            'ERBB2_effect_median': float(group.ERBB2_effect.median()),
            'common_essential_gene_effect_median_per_model': float(group.common_essential_median.median()),
            'nonessential_gene_effect_median_per_model': float(group.nonessential_median.median()),
        }

    regression_data = breast[['ERBB2_effect', 'ERBB2_expr_log2TPM', 'ERBB2_CN_abs']].dropna().copy()
    regression_data['log2_CN_plus_1'] = np.log2(regression_data.ERBB2_CN_abs + 1)
    regressions = {}
    for formula in ['ERBB2_effect ~ ERBB2_expr_log2TPM', 'ERBB2_effect ~ log2_CN_plus_1',
                    'ERBB2_effect ~ ERBB2_expr_log2TPM + log2_CN_plus_1']:
        fit = sm.OLS.from_formula(formula, data=regression_data).fit(cov_type='HC3')
        regressions[formula] = {
            'n': int(fit.nobs), 'r_squared': float(fit.rsquared),
            'coefficients': {k: float(v) for k, v in fit.params.items()},
            'p_values': {k: float(v) for k, v in fit.pvalues.items()},
            'confidence_intervals': {k: [float(x) for x in fit.conf_int().loc[k]] for k in fit.params.index},
        }

    high_table = breast[(breast.ERBB2_CN_abs >= 8) | (breast.ERBB2_expr_log2TPM >= 8)].copy()
    high_table = high_table.sort_values('ERBB2_effect')
    high_records = []
    for _, row in high_table.iterrows():
        high_records.append({
            'model': row.CellLineName, 'legacy_subtype': row.LegacyMolecularSubtype,
            'absolute_CN': None if pd.isna(row.ERBB2_CN_abs) else float(row.ERBB2_CN_abs),
            'expression_log2TPM': None if pd.isna(row.ERBB2_expr_log2TPM) else float(row.ERBB2_expr_log2TPM),
            'ERBB2_effect': float(row.ERBB2_effect),
        })

    result = {
        'release': 'DepMap 24Q2 Public / Figshare article 25880521',
        'n_breast_models_with_gene_effect': int(len(breast)),
        'spearman_erbb2_vs_dependency': {
            'expression': {'n': int(len(breast[['ERBB2_expr_log2TPM', 'ERBB2_effect']].dropna())),
                           'rho': float(rho_expr), 'p': float(p_expr)},
            'absolute_cn': {'n': int(len(breast[['ERBB2_CN_abs', 'ERBB2_effect']].dropna())),
                            'rho': float(rho_cn), 'p': float(p_cn)},
        },
        'expression_group': expr_group,
        'cn_group': cn_group,
        'threshold_sensitivity': sensitivity,
        'genome_wide_expression_rank': expr_rank,
        'genome_wide_cn_rank': cn_rank,
        'controls': {'n_common_essential_genes_matched': len(common),
                     'n_nonessential_genes_matched': len(nonessential),
                     'groups': control_summary},
        'regressions_HC3': regressions,
        'high_or_amplified_models': high_records,
    }
    (OUT / 'depmap_erbb2_analysis.json').write_text(json.dumps(result, indent=2))
    breast.to_csv(OUT / 'depmap_breast_erbb2.csv')

    fig, ax = plt.subplots(figsize=(7, 5))
    valid = breast.dropna(subset=['ERBB2_expr_log2TPM', 'ERBB2_effect'])
    colors = np.where(valid.ERBB2_expr_log2TPM >= 8, '#b2182b', '#4393c3')
    ax.scatter(valid.ERBB2_expr_log2TPM, valid.ERBB2_effect, c=colors, s=42, edgecolor='white', linewidth=.5)
    for _, row in valid.iterrows():
        if row.ERBB2_expr_log2TPM >= 8 or row.ERBB2_effect < -1.2:
            ax.annotate(row.CellLineName, (row.ERBB2_expr_log2TPM, row.ERBB2_effect),
                        xytext=(4, 3), textcoords='offset points', fontsize=7)
    ax.axhline(0, color='grey', linewidth=.8)
    ax.axhline(-1, color='grey', linewidth=.8, linestyle='--')
    ax.axvline(8, color='#b2182b', linewidth=.8, linestyle=':')
    ax.set_xlabel('ERBB2 mRNA (log2 TPM + 1)')
    ax.set_ylabel('ERBB2 CRISPR Chronos gene effect')
    ax.set_title(f'Breast models: Spearman rho={rho_expr:.3f}, n={len(valid)}')
    fig.tight_layout()
    fig.savefig(OUT / 'depmap_erbb2_dependency.png', dpi=170)
    print(json.dumps({k: v for k, v in result.items() if k not in ('high_or_amplified_models',)}, indent=2))
    print('HIGH MODELS')
    for record in high_records:
        print(record)


if __name__ == '__main__':
    main()
