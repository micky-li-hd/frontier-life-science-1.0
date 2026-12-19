#!/usr/bin/env python3
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path('/app')
DATA = ROOT / 'analysis/data'
OUT = ROOT / 'analysis/output'

GENES = ['TNIK', 'COL1A1', 'COL1A2', 'COL3A1', 'FN1', 'ACTA2', 'TAGLN', 'POSTN', 'DCN', 'LUM', 'CTHRC1', 'MMP7']
ECM_GENES = ['COL1A1', 'COL1A2', 'COL3A1', 'FN1', 'ACTA2', 'TAGLN', 'POSTN']
GROUP_TYPES = {
    'Fibroblast_pool': ['Fibroblasts', 'PLIN2+ Fibroblasts', 'HAS1 High Fibroblasts', 'Myofibroblasts'],
    'Myofibroblasts': ['Myofibroblasts'],
    'PLIN2_fibroblasts': ['PLIN2+ Fibroblasts'],
    'Fibroblasts': ['Fibroblasts'],
    'HAS1_fibroblasts': ['HAS1 High Fibroblasts'],
}


def welch_comparison(table):
    ipf = table.loc[table['Diagnosis'] == 'IPF', 'log2_TNIK'].to_numpy()
    control = table.loc[table['Diagnosis'] == 'Control', 'log2_TNIK'].to_numpy()
    if len(ipf) < 3 or len(control) < 3:
        return {'ipf_n': len(ipf), 'control_n': len(control), 'status': 'fewer_than_3_per_group'}
    welch = stats.ttest_ind(ipf, control, equal_var=False)
    mannwhitney = stats.mannwhitneyu(ipf, control)
    return {
        'ipf_n': len(ipf),
        'control_n': len(control),
        'ipf_mean': float(ipf.mean()),
        'control_mean': float(control.mean()),
        'difference_log2CP10K': float(ipf.mean() - control.mean()),
        'welch_p': float(welch.pvalue),
        'mannwhitney_p': float(mannwhitney.pvalue),
    }


def activation_correlations(table):
    ipf = table.loc[table['Diagnosis'] == 'IPF'].copy()
    if len(ipf) < 5:
        return {'status': 'fewer_than_5_IPF_donors', 'n': len(ipf)}
    available = [gene for gene in ECM_GENES if f'log2_{gene}' in ipf]
    z_values = pd.DataFrame(index=ipf.index)
    for gene in available:
        values = ipf[f'log2_{gene}']
        z_values[gene] = (values - values.mean()) / values.std(ddof=1)
    ipf['ECM_zscore'] = z_values.mean(axis=1)
    correlations = {}
    p_values = []
    genes_tested = []
    for gene in GENES[1:]:
        column = f'log2_{gene}'
        if column not in ipf or ipf[column].nunique() < 3:
            continue
        result = stats.spearmanr(ipf['log2_TNIK'], ipf[column])
        correlations[gene] = {
            'rho': float(result.statistic),
            'p': float(result.pvalue),
            'n': int(len(ipf)),
        }
        p_values.append(float(result.pvalue))
        genes_tested.append(gene)
    if p_values:
        order = np.argsort(p_values)
        adjusted = np.empty(len(p_values))
        ranked = np.asarray(p_values)[order] * len(p_values) / np.arange(1, len(p_values) + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        adjusted[order] = np.minimum(ranked, 1.0)
        for gene, q_value in zip(genes_tested, adjusted):
            correlations[gene]['bh_q'] = float(q_value)
    score_result = stats.spearmanr(ipf['log2_TNIK'], ipf['ECM_zscore'])
    pearson_result = stats.pearsonr(ipf['log2_TNIK'], ipf['ECM_zscore'])
    return {
        'n': int(len(ipf)),
        'score_genes': available,
        'score_spearman_rho': float(score_result.statistic),
        'score_spearman_p': float(score_result.pvalue),
        'score_pearson_r': float(pearson_result.statistic),
        'score_pearson_p': float(pearson_result.pvalue),
        'genes': correlations,
    }


def main():
    metadata = pd.read_csv(DATA / 'GSE135893_IPF_metadata.csv.gz')
    metadata = metadata.rename(columns={'Unnamed: 0': 'barcode', 'Sample_Name': 'donor'})
    with gzip.open(DATA / 'GSE135893_barcodes.tsv.gz', 'rt') as barcode_file:
        barcodes = [line.strip() for line in barcode_file]
    with gzip.open(DATA / 'GSE135893_genes.tsv.gz', 'rt') as gene_file:
        matrix_gene_rows = sum(1 for _ in gene_file)
    gene_rows = json.load(open(OUT / 'GSE135893_selected_gene_rows.json'))
    row_to_gene = {rows[0]: gene for gene, rows in gene_rows.items()}
    entries = pd.read_csv(
        OUT / 'GSE135893_selected_entries.tsv.gz',
        sep='\t', header=None, names=['gene_row', 'matrix_column', 'count'],
    )
    entries['gene'] = entries['gene_row'].map(row_to_gene)
    assert entries['gene'].notna().all()
    entries['barcode'] = np.asarray(barcodes)[entries['matrix_column'].to_numpy() - 1]
    entries = entries.merge(
        metadata[['barcode', 'donor', 'Diagnosis', 'Sample_Source', 'celltype']],
        on='barcode', how='inner', validate='many_to_one',
    )
    print(f'metadata_cells={len(metadata)} barcodes={len(barcodes)} selected_entries={len(entries)} merged_entries={len(entries)}')

    all_tables = []
    results = {
        'dataset': 'GSE135893',
        'matrix_gene_rows': matrix_gene_rows,
        'matrix_barcodes': len(barcodes),
        'metadata_cells': int(len(metadata)),
        'selected_entries_in_annotated_cells': int(len(entries)),
        'normalization': 'log2(gene UMI / sum nCount_RNA in donor-cell group * 10000 + 1)',
    }
    for group_name, cell_types in GROUP_TYPES.items():
        cells = metadata.loc[metadata['celltype'].isin(cell_types)].copy()
        base = cells.groupby('donor').agg(
            Diagnosis=('Diagnosis', 'first'),
            Sample_Source=('Sample_Source', 'first'),
            n_cells=('barcode', 'size'),
            total_UMI=('nCount_RNA', 'sum'),
        )
        group_entries = entries.loc[entries['celltype'].isin(cell_types)]
        gene_counts = group_entries.groupby(['donor', 'gene'])['count'].sum().unstack(fill_value=0)
        table = base.join(gene_counts, how='left').fillna(0)
        for gene in GENES:
            if gene not in table:
                table[gene] = 0.0
            table[f'count_{gene}'] = table[gene]
            table[f'log2_{gene}'] = np.log2(table[gene] / table['total_UMI'] * 10000.0 + 1.0)
        positive = group_entries.loc[group_entries['gene'] == 'TNIK'].groupby('donor').size()
        table['TNIK_positive_cells'] = positive.reindex(table.index).fillna(0).astype(int)
        table['TNIK_detection_fraction'] = table['TNIK_positive_cells'] / table['n_cells']
        table['group'] = group_name
        all_tables.append(table.reset_index())
        group_result = {}
        for min_cells in [5, 10, 20]:
            filtered = table.loc[table['n_cells'] >= min_cells]
            filtered = filtered.loc[filtered['Diagnosis'].isin(['IPF', 'Control'])]
            comparison = welch_comparison(filtered)
            comparison['donors'] = {
                diagnosis: list(filtered.index[filtered['Diagnosis'] == diagnosis])
                for diagnosis in ['IPF', 'Control']
            }
            group_result[f'min_cells_{min_cells}'] = comparison
            if min_cells == 10:
                vanderbilt = filtered.loc[filtered['Sample_Source'] == 'Vanderbilt']
                group_result['Vanderbilt_min_cells_10'] = welch_comparison(vanderbilt)
                group_result['activation_within_IPF_min_cells_10'] = activation_correlations(filtered)
        results[group_name] = group_result

    combined = pd.concat(all_tables, ignore_index=True)
    combined.to_csv(OUT / 'GSE135893_donor_pseudobulk.csv', index=False)
    with open(OUT / 'single_cell_results.json', 'w') as output_file:
        json.dump(results, output_file, indent=2)
    print(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
