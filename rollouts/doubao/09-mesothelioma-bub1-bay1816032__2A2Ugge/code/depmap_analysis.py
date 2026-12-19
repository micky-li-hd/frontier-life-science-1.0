import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

ROOT = Path('/app')
TABLES = ROOT / 'analysis/tables'
RESULTS = ROOT / 'analysis/results'
RESULTS.mkdir(exist_ok=True)
TABLES.mkdir(exist_ok=True)


def gene_symbol(column):
    return column.split(' (')[0]


def load_effect(path):
    frame = pd.read_csv(path, index_col=0)
    frame.columns = [gene_symbol(column) for column in frame.columns]
    return frame


def welch_genome_wide(effect, group_ids, other_ids):
    group = effect.index.intersection(group_ids)
    other = effect.index.intersection(other_ids)
    records = []
    for gene in effect.columns:
        group_values = effect.loc[group, gene].dropna().to_numpy()
        other_values = effect.loc[other, gene].dropna().to_numpy()
        if len(group_values) < 10 or len(other_values) < 100:
            continue
        group_n = len(group_values)
        other_n = len(other_values)
        group_mean = group_values.mean()
        other_mean = other_values.mean()
        group_var = group_values.var(ddof=1)
        other_var = other_values.var(ddof=1)
        standard_error_squared = group_var / group_n + other_var / other_n
        difference = group_mean - other_mean
        if standard_error_squared <= 0:
            continue
        degrees_freedom = standard_error_squared ** 2 / (
            (group_var / group_n) ** 2 / (group_n - 1)
            + (other_var / other_n) ** 2 / (other_n - 1)
        )
        t_statistic = difference / np.sqrt(standard_error_squared)
        p_value = 2 * stats.t.sf(abs(t_statistic), degrees_freedom)
        records.append({
            'gene': gene,
            'n_mpm': group_n,
            'n_other': other_n,
            'mean_mpm': group_mean,
            'mean_other': other_mean,
            'difference_mpm_minus_other': difference,
            't': t_statistic,
            'df': degrees_freedom,
            'p': p_value,
        })
    result = pd.DataFrame(records)
    order = np.argsort(result['p'].to_numpy())
    ordered_p = result['p'].to_numpy()[order]
    adjusted = stats.false_discovery_control(ordered_p, method='bh')
    result.loc[order, 'q'] = adjusted
    result['rank_difference_negative'] = result['difference_mpm_minus_other'].rank(method='min')
    return result.sort_values('p')


def comparison(effect, group_ids, reference_ids, label, seed=20261217):
    group = effect.index.intersection(group_ids)
    reference = effect.index.intersection(reference_ids)
    group_values = effect.loc[group, 'BUB1'].dropna().to_numpy()
    reference_values = effect.loc[reference, 'BUB1'].dropna().to_numpy()
    if len(group_values) < 2 or len(reference_values) < 2:
        return {
            'comparison': label,
            'n_group': len(group_values),
            'n_reference': len(reference_values),
            'group_values': group_values.tolist(),
            'reference_values': reference_values.tolist(),
            'note': 'Fewer than two observations in one group; no two-group test performed.',
        }
    test = stats.ttest_ind(group_values, reference_values, equal_var=False)
    mannwhitney = stats.mannwhitneyu(group_values, reference_values, alternative='two-sided')
    pooled_sd = np.sqrt(
        ((len(group_values) - 1) * group_values.var(ddof=1)
         + (len(reference_values) - 1) * reference_values.var(ddof=1))
        / (len(group_values) + len(reference_values) - 2)
    )
    rng = np.random.default_rng(seed)
    bootstrap_differences = np.array([
        rng.choice(group_values, len(group_values), replace=True).mean()
        - rng.choice(reference_values, len(reference_values), replace=True).mean()
        for _ in range(10000)
    ])
    degrees_freedom = len(group_values) + len(reference_values) - 2
    hedges_correction = 1 - 3 / (4 * degrees_freedom - 1)
    hedges_g = (group_values.mean() - reference_values.mean()) / pooled_sd * hedges_correction
    return {
        'comparison': label,
        'n_group': len(group_values),
        'n_reference': len(reference_values),
        'group_mean': float(group_values.mean()),
        'group_median': float(np.median(group_values)),
        'group_sd': float(group_values.std(ddof=1)),
        'reference_mean': float(reference_values.mean()),
        'reference_median': float(np.median(reference_values)),
        'reference_sd': float(reference_values.std(ddof=1)),
        'difference_mean': float(group_values.mean() - reference_values.mean()),
        'difference_ci95': [float(np.quantile(bootstrap_differences, 0.025)), float(np.quantile(bootstrap_differences, 0.975))],
        'hedges_g': float(hedges_g),
        'welch_t': float(test.statistic),
        'welch_p': float(test.pvalue),
        'mannwhitney_u': float(mannwhitney.statistic),
        'mannwhitney_p': float(mannwhitney.pvalue),
        'group_n_lt_minus_0.5': int((group_values < -0.5).sum()),
        'group_n_lt_minus_1': int((group_values < -1).sum()),
    }


def weighted_median(values, weights):
    order = np.argsort(values)
    sorted_values = values[order]
    sorted_weights = weights[order]
    cumulative = np.cumsum(sorted_weights)
    return float(sorted_values[np.searchsorted(cumulative, cumulative[-1] / 2)])


def copy_number_metrics(segment_path):
    segments = pd.read_csv(segment_path)
    segments = segments[
        segments['Chromosome'].astype(str).isin([str(number) for number in range(1, 23)])
        & (segments['Num_Probes'] >= 10)
        & (segments['End'] > segments['Start'])
        & segments['Segment_Mean'].notna()
    ].copy()
    segments['length'] = segments['End'] - segments['Start']
    records = []
    chromosome_records = []
    for model_id, model_segments in segments.groupby('DepMap_ID'):
        ratios = model_segments['Segment_Mean'].clip(lower=1e-6).to_numpy()
        lengths = model_segments['length'].to_numpy()
        neutral = weighted_median(ratios, lengths)
        log_deviation = np.log2(ratios / neutral)
        absolute_deviation = np.abs(log_deviation)
        total_length = lengths.sum()
        records.append({
            'DepMap_ID': model_id,
            'cn_neutral_ratio': neutral,
            'cn_genome_burden': float(np.sum(lengths * absolute_deviation) / total_length),
            'cn_fraction_abs_log2dev_gt_0.2': float(np.sum(lengths * (absolute_deviation > 0.2)) / total_length),
        })
        altered_chromosomes = 0
        evaluated_chromosomes = 0
        for chromosome, chromosome_segments in model_segments.groupby('Chromosome'):
            chromosome_lengths = chromosome_segments['length'].to_numpy()
            chromosome_ratios = chromosome_segments['Segment_Mean'].clip(lower=1e-6).to_numpy()
            chromosome_ratio = np.sum(chromosome_lengths * chromosome_ratios) / chromosome_lengths.sum()
            chromosome_deviation = float(np.log2(chromosome_ratio / neutral))
            evaluated_chromosomes += 1
            altered_chromosomes += int(abs(chromosome_deviation) > 0.2)
            chromosome_records.append({
                'DepMap_ID': model_id,
                'chromosome': chromosome,
                'weighted_ratio': chromosome_ratio,
                'log2_deviation_from_neutral': chromosome_deviation,
            })
        records[-1]['cn_altered_chromosomes'] = altered_chromosomes
        records[-1]['cn_evaluated_chromosomes'] = evaluated_chromosomes
    return pd.DataFrame(records).set_index('DepMap_ID'), pd.DataFrame(chromosome_records)


def partial_spearman(frame, x_column, y_column, covariate_columns):
    columns = [x_column, y_column] + covariate_columns
    complete = frame[columns].dropna()
    if len(complete) < 8:
        return {'n': len(complete), 'rho': np.nan, 'p': np.nan}
    ranks = complete.rank(method='average')
    design = sm.add_constant(ranks[covariate_columns].to_numpy(), has_constant='add')
    x_residuals = ranks[x_column].to_numpy() - design @ np.linalg.lstsq(design, ranks[x_column].to_numpy(), rcond=None)[0]
    y_residuals = ranks[y_column].to_numpy() - design @ np.linalg.lstsq(design, ranks[y_column].to_numpy(), rcond=None)[0]
    result = stats.pearsonr(x_residuals, y_residuals)
    return {'n': len(complete), 'rho': float(result.statistic), 'p': float(result.pvalue)}


def expression_analysis(effect, mpm_ids, all_ids):
    expression_path = ROOT / 'data/raw/depmap22q2/CCLE_expression.csv'
    target_symbols = {
        'BUB1', 'BUB1B', 'BUB3', 'MAD1L1', 'MAD2L1', 'CDC20',
        'MKI67', 'CCNB1', 'CDK1', 'AURKB', 'PLK1', 'TOP2A', 'BIRC5',
    }
    header = pd.read_csv(expression_path, nrows=0)
    first_column = header.columns[0]
    use_columns = [first_column] + [column for column in header.columns if gene_symbol(column) in target_symbols]
    expression = pd.read_csv(expression_path, usecols=use_columns, index_col=0)
    expression.columns = [gene_symbol(column) for column in expression.columns]
    expression = expression[~expression.index.duplicated(keep='first')]
    sac_genes = ['BUB1B', 'BUB3', 'MAD1L1', 'MAD2L1', 'CDC20']
    proliferation_genes = ['MKI67', 'CCNB1', 'CDK1', 'AURKB', 'PLK1', 'TOP2A', 'BIRC5']
    for signature_name, genes in [('SAC_core_without_BUB1', sac_genes), ('proliferation', proliferation_genes)]:
        available = [gene for gene in genes if gene in expression.columns]
        z_scores = (expression[available] - expression[available].mean()) / expression[available].std(ddof=1)
        expression[signature_name] = z_scores.mean(axis=1)
    bub1_columns = [column for column in effect.columns if column in {'BUB1', 'BUB1B', 'BUB3', 'MAD1L1', 'MAD2L1', 'CDC20'}]
    merged = expression.join(effect[bub1_columns].add_prefix('effect_'), how='inner')
    merged = merged.join(copy_metrics, how='left')
    mpm = merged.index.intersection(mpm_ids)
    rows = []
    for population, identifiers in [('MPM', mpm), ('all', merged.index.intersection(all_ids))]:
        subset = merged.loc[identifiers]
        for variable in ['BUB1', 'SAC_core_without_BUB1', 'proliferation', 'cn_genome_burden', 'cn_altered_chromosomes']:
            if variable not in subset:
                continue
            complete = subset[['effect_BUB1', variable]].dropna()
            if len(complete) >= 8:
                correlation = stats.spearmanr(complete['effect_BUB1'], complete[variable])
                rows.append({
                    'population': population,
                    'x': variable,
                    'y': 'BUB1_gene_effect',
                    'n': len(complete),
                    'rho': correlation.statistic,
                    'p': correlation.pvalue,
                    'proliferation_adjusted': False,
                })
                if variable != 'proliferation':
                    adjusted = partial_spearman(subset, 'effect_BUB1', variable, ['proliferation'])
                    rows.append({
                        'population': population,
                        'x': variable,
                        'y': 'BUB1_gene_effect',
                        'proliferation_adjusted': True,
                        **adjusted,
                    })
        for sac_gene in ['BUB1B', 'BUB3', 'MAD1L1', 'MAD2L1', 'CDC20']:
            if f'effect_{sac_gene}' not in subset:
                continue
            complete = subset[['effect_BUB1', f'effect_{sac_gene}']].dropna()
            if len(complete) >= 8:
                correlation = stats.spearmanr(complete['effect_BUB1'], complete[f'effect_{sac_gene}'])
                rows.append({
                    'population': population,
                    'x': f'effect_{sac_gene}',
                    'y': 'BUB1_gene_effect',
                    'n': len(complete),
                    'rho': correlation.statistic,
                    'p': correlation.pvalue,
                })
    merged.to_csv(TABLES / 'depmap22q2_model_features.csv')
    return pd.DataFrame(rows), merged


summary = {}
effect22 = load_effect(ROOT / 'data/raw/depmap22q2/CRISPR_gene_effect.csv')
info22 = pd.read_csv(ROOT / 'data/raw/depmap22q2/sample_info.csv').set_index('DepMap_ID')
mpm22 = info22.index[(info22['lineage'] == 'lung') & (info22['lineage_subtype'] == 'mesothelioma')]
noncancer22 = info22.index[info22['primary_disease'] == 'Non-Cancerous']
summary['release22q2_shape'] = list(effect22.shape)
summary['release22q2_mpm_screened'] = len(effect22.index.intersection(mpm22))
summary['release22q2_noncancer_screened'] = len(effect22.index.intersection(noncancer22))
summary['release22q2_comparisons'] = [
    comparison(effect22, mpm22, effect22.index.difference(mpm22), 'MPM_vs_all_other_22Q2'),
    comparison(effect22, mpm22, noncancer22, 'MPM_vs_noncancerous_nonmesothelial_22Q2'),
]
genome22 = welch_genome_wide(effect22, mpm22, effect22.index.difference(mpm22))
genome22.to_csv(TABLES / 'mpm_vs_other_genome_wide_22q2.csv', index=False)
bub1_genome = genome22.loc[genome22['gene'] == 'BUB1'].iloc[0].to_dict()
bub1_genome['rank_by_negative_difference'] = int(genome22.loc[genome22['gene'] == 'BUB1', 'rank_difference_negative'].iloc[0])
bub1_genome['genes_tested'] = len(genome22)
summary['release22q2_bub1_genome_wide'] = bub1_genome

growth = pd.read_csv(ROOT / 'data/raw/depmap22q2/Achilles_cell_line_growth_rate.csv', index_col=0)
common = pd.read_csv(ROOT / 'data/raw/depmap22q2/common_essentials.csv')['gene']
nonessential = pd.read_csv(ROOT / 'data/raw/depmap22q2/nonessentials.csv')['gene']
common_genes = [gene_symbol(column) for column in common]
nonessential_genes = [gene_symbol(column) for column in nonessential]
common_available = [gene for gene in common_genes if gene in effect22.columns]
nonessential_available = [gene for gene in nonessential_genes if gene in effect22.columns]
control_features = pd.DataFrame(index=effect22.index)
control_features['common_essential_median'] = effect22[common_available].median(axis=1)
control_features['nonessential_median'] = effect22[nonessential_available].median(axis=1)
control_features['growth_rate'] = growth.iloc[:, 0]
control_features['MPM'] = control_features.index.isin(mpm22).astype(int)
control_features['BUB1'] = effect22['BUB1']
control_features.to_csv(TABLES / 'depmap22q2_control_features.csv')
regression_data = control_features[['BUB1', 'MPM', 'growth_rate', 'common_essential_median']].dropna()
design = sm.add_constant(regression_data[['MPM', 'growth_rate', 'common_essential_median']])
model = sm.OLS(regression_data['BUB1'], design).fit(cov_type='HC3')
summary['release22q2_adjusted_regression'] = {
    'n': int(len(regression_data)),
    'parameters': {name: {'coefficient': float(value), 'p': float(model.pvalues[name]), 'ci95': [float(model.conf_int().loc[name, 0]), float(model.conf_int().loc[name, 1])]} for name, value in model.params.items()},
}

effect24 = load_effect(ROOT / 'data/raw/depmap24q4_CRISPRGeneEffect.csv')
model24 = pd.read_csv(ROOT / 'data/raw/depmap24q4_Model.csv').set_index('ModelID')
mpm24 = model24.index[model24['OncotreePrimaryDisease'] == 'Pleural Mesothelioma']
noncancer24 = model24.index[(model24['OncotreePrimaryDisease'] == 'Non-Cancerous') | (model24['OncotreeLineage'] == 'Normal')]
normal_lung24 = noncancer24.intersection(model24.index[model24['OncotreeLineage'] == 'Lung'])
summary['release24q4_shape'] = list(effect24.shape)
summary['release24q4_mpm_screened'] = len(effect24.index.intersection(mpm24))
summary['release24q4_noncancer_screened'] = len(effect24.index.intersection(noncancer24))
summary['release24q4_normal_lung_screened'] = len(effect24.index.intersection(normal_lung24))
summary['release24q4_comparisons'] = [
    comparison(effect24, mpm24, effect24.index.difference(mpm24), 'MPM_vs_all_other_24Q4'),
    comparison(effect24, mpm24, noncancer24, 'MPM_vs_noncancerous_nonmesothelial_24Q4'),
    comparison(effect24, mpm24, normal_lung24, 'MPM_vs_noncancerous_lung_24Q4'),
]
per_model = effect24[['BUB1']].copy()
per_model['MPM'] = per_model.index.isin(mpm24)
per_model['noncancerous'] = per_model.index.isin(noncancer24)
per_model['CellLineName'] = model24['CellLineName']
per_model['OncotreeLineage'] = model24['OncotreeLineage']
per_model['OncotreePrimaryDisease'] = model24['OncotreePrimaryDisease']
per_model.to_csv(TABLES / 'bub1_gene_effect_24q4_per_model.csv')
genome24 = welch_genome_wide(effect24, mpm24, effect24.index.difference(mpm24))
genome24.to_csv(TABLES / 'mpm_vs_other_genome_wide_24q4.csv', index=False)
bub1_genome24 = genome24.loc[genome24['gene'] == 'BUB1'].iloc[0].to_dict()
bub1_genome24['rank_by_negative_difference'] = int(genome24.loc[genome24['gene'] == 'BUB1', 'rank_difference_negative'].iloc[0])
bub1_genome24['genes_tested'] = len(genome24)
summary['release24q4_bub1_genome_wide'] = bub1_genome24

copy_metrics, chromosome_metrics = copy_number_metrics(ROOT / 'data/raw/depmap22q2/CCLE_segment_cn.csv')
copy_metrics.to_csv(TABLES / 'depmap22q2_cn_metrics.csv')
chromosome_metrics.to_csv(TABLES / 'depmap22q2_chromosome_cn.csv', index=False)
expression_correlations, features = expression_analysis(effect22, mpm22, effect22.index)
expression_correlations.to_csv(TABLES / 'bub1_sac_aneuploidy_correlations.csv', index=False)
summary['mpm_cn_correlations'] = expression_correlations[(expression_correlations['population'] == 'MPM') & expression_correlations['x'].isin(['cn_genome_burden', 'cn_altered_chromosomes'])].to_dict(orient='records')
summary['mpm_expression_correlations'] = expression_correlations[(expression_correlations['population'] == 'MPM') & expression_correlations['x'].isin(['BUB1', 'SAC_core_without_BUB1', 'proliferation'])].to_dict(orient='records')
summary['mpm_codependency_correlations'] = expression_correlations[(expression_correlations['population'] == 'MPM') & expression_correlations['x'].str.startswith('effect_')].to_dict(orient='records')

with open(RESULTS / 'depmap_summary.json', 'w') as handle:
    json.dump(summary, handle, indent=2)
print(json.dumps(summary, indent=2))
print('\nMPM per-model 24Q4')
print(per_model.loc[per_model['MPM'], ['CellLineName', 'BUB1']].sort_values('BUB1').to_string())
print('\nMPM expression/CN features')
print(features.loc[features.index.intersection(mpm22), ['effect_BUB1', 'BUB1', 'SAC_core_without_BUB1', 'proliferation', 'cn_genome_burden', 'cn_altered_chromosomes']].sort_values('effect_BUB1').to_string())
