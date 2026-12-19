import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT = Path('/app')
QUANT = ROOT / 'analysis/rna_seq_salmon'
TABLES = ROOT / 'analysis/tables'
RESULTS = ROOT / 'analysis/results'


def transcript_map():
    mapping = {}
    with (ROOT / 'data/raw/transcriptome/gencode.v44.transcripts.fa.gz').open('rb') as handle:
        import gzip
        with gzip.GzipFile(fileobj=handle) as decompressed:
            for raw_line in decompressed:
                if not raw_line.startswith(b'>'):
                    continue
                fields = raw_line.decode().rstrip('\n').lstrip('>').split('|')
                mapping[fields[0]] = {'gene_id': fields[1].split('.')[0], 'gene_symbol': fields[5], 'gene_type': fields[7]}
    return mapping


def load_counts(mapping):
    count_frames = []
    metadata_rows = []
    manifest = pd.read_csv(TABLES / 'bub1_perturbation_run_manifest.csv')
    for run in manifest.itertuples(index=False):
        quant_path = QUANT / run.run_accession / 'quant.sf'
        if not quant_path.exists():
            continue
        quant = pd.read_csv(quant_path, sep='\t')
        quant['gene_symbol'] = quant['Name'].map(lambda name: mapping[name.split('|')[0]]['gene_symbol'])
        gene_counts = quant.groupby('gene_symbol')['NumReads'].sum().rename(run.run_accession)
        count_frames.append(gene_counts)
        metadata_rows.append({
            'run_accession': run.run_accession,
            'cell_line': run.cell_line,
            'condition': 'BUB1_KO' if run.condition == 'BUB1 knockout' else 'Renilla_KO',
            'replicate': f'rep{run.replicate}',
        })
    counts = pd.concat(count_frames, axis=1).fillna(0).T
    counts = counts.round().astype(int)
    metadata = pd.DataFrame(metadata_rows).set_index('run_accession').loc[counts.index]
    return counts, metadata


def main():
    mapping = transcript_map()
    counts, metadata = load_counts(mapping)
    print('loaded counts', counts.shape)
    print(metadata.to_string())
    n_genes_before_filter = int(counts.shape[1])
    counts = counts.loc[:, counts.sum(axis=0) >= 10]
    dds = DeseqDataSet(
        counts=counts,
        metadata=metadata,
        design='~cell_line + replicate + condition',
        ref_level=['condition', 'Renilla_KO'],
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
    differential = differential.sort_values('padj')
    differential.to_csv(TABLES / 'bub1_ko_deseq2_all_genes.csv')
    normalized = pd.DataFrame(
        dds.layers['normed_counts'],
        index=counts.index,
        columns=counts.columns,
    )
    normalized.to_csv(TABLES / 'bub1_ko_normalized_counts.csv')
    dds.obs.to_csv(TABLES / 'bub1_ko_deseq_sample_observations.csv')
    sample_correlation = np.log2(normalized + 1).T.corr(method='spearman')
    sample_correlation.to_csv(TABLES / 'bub1_ko_sample_spearman.csv')

    sac_genes = ['BUB1', 'BUB1B', 'BUB3', 'MAD1L1', 'MAD2L1', 'CDC20']
    proliferation_genes = ['MKI67', 'CCNB1', 'CDK1', 'AURKB', 'PLK1', 'TOP2A', 'BIRC5']
    target_genes = sorted(set(sac_genes + proliferation_genes + ['CDKN1A', 'MDM2', 'BBC3', 'GADD45A']))
    target_table = differential.loc[differential.index.intersection(target_genes)].copy()
    target_table['sac_core'] = target_table.index.isin(sac_genes)
    target_table['proliferation'] = target_table.index.isin(proliferation_genes)
    target_table.to_csv(TABLES / 'bub1_ko_target_genes.csv')

    line_effects = []
    for cell_line in metadata.cell_line.unique():
        ko_samples = metadata.index[(metadata.cell_line == cell_line) & (metadata.condition == 'BUB1_KO')]
        control_samples = metadata.index[(metadata.cell_line == cell_line) & (metadata.condition == 'Renilla_KO')]
        ko_mean = normalized.loc[ko_samples].mean(axis=0)
        control_mean = normalized.loc[control_samples].mean(axis=0)
        log_fold_change = np.log2((ko_mean + 0.5) / (control_mean + 0.5))
        for gene in target_genes:
            if gene in log_fold_change.index:
                line_effects.append({'cell_line': cell_line, 'gene': gene, 'log2FC_BUB1_KO_vs_Renilla': log_fold_change[gene]})
    line_effects = pd.DataFrame(line_effects)
    line_effects.to_csv(TABLES / 'bub1_ko_target_gene_line_effects.csv', index=False)

    tested = differential.dropna(subset=['log2FoldChange'])
    set_tests = []
    for set_name, genes in [('SAC_core', sac_genes), ('SAC_downstream_without_BUB1', sac_genes[1:]), ('proliferation', proliferation_genes)]:
        in_set = tested.index.intersection(genes)
        outside = tested.index.difference(genes)
        test = stats.mannwhitneyu(
            tested.loc[in_set, 'log2FoldChange'],
            tested.loc[outside, 'log2FoldChange'],
            alternative='two-sided',
        )
        set_tests.append({
            'set': set_name,
            'n_set': len(in_set),
            'median_log2FC_set': float(tested.loc[in_set, 'log2FoldChange'].median()),
            'median_log2FC_other_genes': float(tested.loc[outside, 'log2FoldChange'].median()),
            'mannwhitney_p': float(test.pvalue),
        })
    pd.DataFrame(set_tests).to_csv(TABLES / 'bub1_ko_gene_set_tests.csv', index=False)

    significant = differential[(differential.padj < 0.05) & (differential.log2FoldChange.abs() >= 1)]
    replicate_correlations = []
    for cell_line in metadata.cell_line.unique():
        for replicate in metadata.replicate.unique():
            ko_sample = metadata.index[(metadata.cell_line == cell_line) & (metadata.condition == 'BUB1_KO') & (metadata.replicate == replicate)][0]
            control_sample = metadata.index[(metadata.cell_line == cell_line) & (metadata.condition == 'Renilla_KO') & (metadata.replicate == replicate)][0]
            replicate_correlations.append({
                'cell_line': cell_line,
                'replicate': replicate,
                'spearman_log2_norm_counts_KO_vs_control': float(sample_correlation.loc[ko_sample, control_sample]),
            })
    summary = {
        'n_samples': len(counts),
        'n_genes_before_filter': n_genes_before_filter,
        'n_genes_tested': int(len(tested)),
        'design': '~cell_line + replicate + condition',
        'contrast': 'BUB1_KO vs Renilla_KO',
        'n_significant_padj0.05_absLFC1': int(len(significant)),
        'n_up': int((significant.log2FoldChange > 0).sum()),
        'n_down': int((significant.log2FoldChange < 0).sum()),
        'bub1': differential.loc['BUB1'].to_dict() if 'BUB1' in differential.index else None,
        'target_genes': target_table.drop(columns=['gene_symbol']).reset_index().to_dict(orient='records'),
        'gene_set_tests': set_tests,
        'within_line_replicate_correlations': replicate_correlations,
    }
    (RESULTS / 'bub1_rna_deseq_summary.json').write_text(json.dumps(summary, indent=2, default=float))
    print(json.dumps({key: value for key, value in summary.items() if key not in ['target_genes', 'within_line_replicate_correlations']}, indent=2))
    print(target_table[['log2FoldChange', 'padj', 'baseMean']].to_string())
    print(line_effects.pivot(index='gene', columns='cell_line', values='log2FC_BUB1_KO_vs_Renilla').loc[target_genes].to_string())


if __name__ == '__main__':
    main()
