#!/usr/bin/env python3
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.mixture import GaussianMixture
from sklearn.metrics import roc_auc_score

DATA = Path('/app/data/tcga')
OUT = Path('/app/analysis/results')


def gene_row(path, gene):
    for chunk in pd.read_csv(path, sep='\t', index_col=0, chunksize=500):
        if gene in chunk.index:
            return chunk.loc[gene].astype(float)
    raise KeyError(gene)


def auc_bootstrap(y, score, seed=17, n_boot=2000):
    rng = np.random.default_rng(seed)
    y = np.asarray(y)
    score = np.asarray(score)
    values = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(y), len(y))
        if len(np.unique(y[idx])) == 2:
            values.append(roc_auc_score(y[idx], score[idx]))
    return [float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))]


def clinical_validation(clinical, status_col, common, expression, cna):
    status = clinical[status_col]
    status = status[status.isin(['Positive', 'Negative'])]
    ids = status.index.intersection(common)
    y = (status.loc[ids] == 'Positive').astype(int).to_numpy()
    result = {
        'status_column': status_col,
        'n': len(ids),
        'positive': int(y.sum()),
        'negative': int(len(y) - y.sum()),
        'expression_auc': float(roc_auc_score(y, expression.loc[ids])),
        'expression_auc_95ci': auc_bootstrap(y, expression.loc[ids]),
        'cna_auc': float(roc_auc_score(y, cna.loc[ids])),
        'cna_auc_95ci': auc_bootstrap(y, cna.loc[ids]),
        'expression_median_positive': float(expression.loc[ids][y == 1].median()),
        'expression_median_negative': float(expression.loc[ids][y == 0].median()),
        'expression_mannwhitney_p': float(stats.mannwhitneyu(expression.loc[ids][y == 1], expression.loc[ids][y == 0]).pvalue),
        'cna_by_status': pd.crosstab(status.loc[ids], cna.loc[ids]).to_dict(),
    }
    return result


def main():
    expression = gene_row(DATA / 'HiSeqV2.gz', 'ERBB2')
    cna = gene_row(DATA / 'Gistic2_thresholded.gz', 'ERBB2')
    common = expression.index.intersection(cna.index)
    expression = expression.loc[common]
    cna = cna.loc[common]
    clinical = pd.read_csv(DATA / 'BRCA_clinicalMatrix.tsv', sep='\t', index_col=0, low_memory=False)

    groups = {}
    for value, group in expression.groupby(cna):
        groups[str(int(value))] = {
            'n': int(len(group)),
            'mean': float(group.mean()),
            'median': float(group.median()),
            'sd': float(group.std()),
            'q25': float(group.quantile(.25)),
            'q75': float(group.quantile(.75)),
        }
    kruskal = stats.kruskal(*[expression[cna == value] for value in sorted(cna.unique())])
    rho, rho_p = stats.spearmanr(cna, expression)
    high_amp = cna == 2
    amp_auc = roc_auc_score(high_amp, expression)
    amp_auc_ci = auc_bootstrap(high_amp.astype(int), expression)

    x = expression.to_numpy().reshape(-1, 1)
    bic = {}
    models = {}
    for k in [1, 2, 3]:
        model = GaussianMixture(n_components=k, random_state=17, n_init=20).fit(x)
        bic[str(k)] = float(model.bic(x))
        models[k] = model
    mixture = models[2]
    high_component = int(np.argmax(mixture.means_.ravel()))
    grid = np.linspace(expression.min(), expression.max(), 20000)
    posterior = mixture.predict_proba(grid.reshape(-1, 1))[:, high_component]
    crossings = grid[posterior > .5]
    threshold = float(crossings[0])
    high_expr = pd.Series(mixture.predict_proba(x)[:, high_component] > .5, index=common)

    result = {
        'n_primary_tumors_with_expression_and_cna': int(len(common)),
        'cna_counts': {str(int(k)): int(v) for k, v in cna.value_counts().sort_index().items()},
        'expression_by_gistic_cna': groups,
        'spearman_cna_vs_expression': {'rho': float(rho), 'p': float(rho_p)},
        'kruskal_across_cna_groups': {'statistic': float(kruskal.statistic), 'p': float(kruskal.pvalue)},
        'high_level_amplification_gistic_2': {
            'n': int(high_amp.sum()),
            'fraction': float(high_amp.mean()),
            'expression_auc': float(amp_auc),
            'expression_auc_95ci': amp_auc_ci,
            'median_expression_amplified': float(expression[high_amp].median()),
            'median_expression_not_amplified': float(expression[~high_amp].median()),
            'mannwhitney_p': float(stats.mannwhitneyu(expression[high_amp], expression[~high_amp]).pvalue),
        },
        'two_component_expression_mixture': {
            'bic': bic,
            'means': [float(v) for v in mixture.means_.ravel()],
            'weights': [float(v) for v in mixture.weights_],
            'posterior_0.5_threshold_log2_expression': threshold,
            'n_high_expression': int(high_expr.sum()),
            'fraction_high_expression': float(high_expr.mean()),
        },
        'overlap_high_expression_and_cna2': {
            'both': int((high_expr & high_amp).sum()),
            'high_expression_only': int((high_expr & ~high_amp).sum()),
            'cna2_only': int((~high_expr & high_amp).sum()),
            'neither': int((~high_expr & ~high_amp).sum()),
        },
        'clinical_validation': [
            clinical_validation(clinical, 'HER2_Final_Status_nature2012', common, expression, cna),
            clinical_validation(clinical, 'lab_proc_her2_neu_immunohistochemistry_receptor_status', common, expression, cna),
        ],
        'source_urls': {
            'expression': 'https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/HiSeqV2.gz',
            'cna': 'https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz',
            'clinical': 'https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/BRCA_clinicalMatrix',
        },
    }
    (OUT / 'tcga_erbb2_analysis.json').write_text(json.dumps(result, indent=2))
    pd.DataFrame({'ERBB2_expression_log2': expression, 'GISTIC2_ERBB2_cna': cna,
                  'expression_mixture_high': high_expr}).to_csv(OUT / 'tcga_erbb2_by_sample.csv')

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    order = sorted(cna.unique())
    axes[0].boxplot([expression[cna == value] for value in order], tick_labels=[str(int(v)) for v in order], showfliers=False)
    jitter_rng = np.random.default_rng(17)
    for i, value in enumerate(order, 1):
        vals = expression[cna == value]
        jitter = jitter_rng.normal(0, .045, len(vals))
        axes[0].scatter(np.full(len(vals), i) + jitter, vals, s=5, alpha=.25)
    axes[0].set_xlabel('GISTIC2 ERBB2 copy-number call')
    axes[0].set_ylabel('ERBB2 mRNA (log2 normalized expression)')
    axes[0].set_title(f'TCGA BRCA, n={len(common)}')
    for status_col, label in [('HER2_Final_Status_nature2012', 'HER2 final status'),
                              ('lab_proc_her2_neu_immunohistochemistry_receptor_status', 'HER2 IHC')]:
        status = clinical[status_col]
        ids = status[status.isin(['Positive', 'Negative'])].index.intersection(common)
        y = (status.loc[ids] == 'Positive').astype(int)
        from sklearn.metrics import roc_curve
        fpr, tpr, _ = roc_curve(y, expression.loc[ids])
        auc = roc_auc_score(y, expression.loc[ids])
        axes[1].plot(fpr, tpr, label=f'{label}, AUC={auc:.3f}, n={len(ids)}')
    axes[1].plot([0, 1], [0, 1], 'k--', linewidth=.8)
    axes[1].set_xlabel('False-positive rate')
    axes[1].set_ylabel('True-positive rate')
    axes[1].set_title('ERBB2 expression vs clinical HER2 status')
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / 'tcga_erbb2_cna_clinical.png', dpi=170)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
