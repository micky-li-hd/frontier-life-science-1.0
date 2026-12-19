import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

sys.path.insert(0, '/app/analysis')
from bub1_rna_deseq import transcript_map, load_counts

ROOT = Path('/app')
TABLES = ROOT / 'analysis/tables'
RESULTS = ROOT / 'analysis/results'
counts, metadata = load_counts(transcript_map())
keep = metadata.index[metadata.cell_line != 'H2052']
counts = counts.loc[keep]
metadata = metadata.loc[keep]
counts = counts.loc[:, counts.sum(axis=0) >= 10]
dds = DeseqDataSet(
    counts=counts,
    metadata=metadata,
    design='~cell_line + replicate + condition',
    refit_cooks=True,
    n_cpus=4,
    quiet=True,
)
dds.deseq2()
statistical_result = DeseqStats(
    dds,
    contrast=['condition', 'BUB1_KO', 'Renilla_KO'],
    alpha=0.05,
    cooks_filter=True,
    independent_filter=True,
    n_cpus=4,
    quiet=True,
)
statistical_result.summary()
differential = statistical_result.results_df.copy()
differential['gene_symbol'] = differential.index
differential.to_csv(TABLES / 'bub1_ko_deseq2_without_H2052_all_genes.csv')
sac_genes = ['BUB1', 'BUB1B', 'BUB3', 'MAD1L1', 'MAD2L1', 'CDC20']
proliferation_genes = ['MKI67', 'CCNB1', 'CDK1', 'AURKB', 'PLK1', 'TOP2A', 'BIRC5']
tested = differential.dropna(subset=['log2FoldChange'])
set_rows = []
for set_name, genes in [('SAC_core', sac_genes), ('SAC_downstream_without_BUB1', sac_genes[1:]), ('proliferation', proliferation_genes)]:
    in_set = tested.index.intersection(genes)
    outside = tested.index.difference(genes)
    test = stats.mannwhitneyu(tested.loc[in_set, 'log2FoldChange'], tested.loc[outside, 'log2FoldChange'], alternative='two-sided')
    set_rows.append({
        'set': set_name,
        'n_set': len(in_set),
        'median_log2FC_set': float(tested.loc[in_set, 'log2FoldChange'].median()),
        'median_log2FC_other_genes': float(tested.loc[outside, 'log2FoldChange'].median()),
        'mannwhitney_p': float(test.pvalue),
    })
target_rows = differential.loc[differential.index.intersection(sac_genes + proliferation_genes + ['CDKN1A'])].copy()
summary = {
    'excluded_cell_line': 'H2052',
    'n_samples': len(counts),
    'n_genes_tested': int(len(tested)),
    'bub1': differential.loc['BUB1'].to_dict(),
    'cdkn1a': differential.loc['CDKN1A'].to_dict(),
    'gene_set_tests': set_rows,
    'target_genes': target_rows.drop(columns=['gene_symbol']).reset_index().to_dict(orient='records'),
}
(RESULTS / 'bub1_rna_without_H2052_summary.json').write_text(json.dumps(summary, indent=2, default=float))
print(json.dumps({key: value for key, value in summary.items() if key != 'target_genes'}, indent=2))
print(target_rows[['log2FoldChange', 'padj']].to_string())
