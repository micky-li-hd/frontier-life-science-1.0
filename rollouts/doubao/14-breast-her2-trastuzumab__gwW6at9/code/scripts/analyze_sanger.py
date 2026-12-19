#!/usr/bin/env python3
import csv
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

OUT = Path('/app/analysis/results')
ROOT = Path('/app/data')


def main():
    models = pd.read_csv(ROOT / 'sanger/models.csv.gz').set_index('model_id')
    archive = zipfile.ZipFile(ROOT / 'sanger/fitness.zip')
    member = archive.namelist()[0]
    with archive.open(member) as raw:
        reader = csv.reader(io.TextIOWrapper(raw), delimiter='\t')
        header_rows = [next(reader) for _ in range(4)]
    model_ids = header_rows[1][3:]
    sources = header_rows[2][3:]
    qc = header_rows[3][3:]
    breast_ids = set(models.index[models.tissue.eq('Breast')])
    selected = []
    for offset, (sid, source, pass_qc) in enumerate(zip(model_ids, sources, qc)):
        if source == 'Sanger' and pass_qc == 'TRUE' and sid in breast_ids:
            selected.append((offset + 3, sid))
    usecols = [1] + [position for position, _ in selected]
    names = ['symbol'] + [sid for _, sid in selected]
    with archive.open(member) as raw:
        fitness = pd.read_csv(raw, sep='\t', skiprows=5, header=None, usecols=usecols,
                              names=names, engine='c')
    fitness = fitness.drop_duplicates('symbol').set_index('symbol')
    fitness = fitness.apply(pd.to_numeric, errors='coerce')

    depmap_expression = pd.read_csv(ROOT / 'depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv',
                                    index_col=0, usecols=['Unnamed: 0', 'ERBB2 (2064)'])['ERBB2 (2064)']
    depmap_cn = pd.read_csv(ROOT / 'depmap/OmicsAbsoluteCNGene.csv', index_col=0,
                            usecols=['Unnamed: 0', 'ERBB2 (2064)'])['ERBB2 (2064)']
    records = []
    for sid in fitness.columns:
        broad = models.loc[sid, 'BROAD_ID']
        records.append({
            'SIDM': sid, 'model_name': models.loc[sid, 'model_name'], 'BROAD_ID': broad,
            'ERBB2_fitness': fitness.loc['ERBB2', sid],
            'ERBB2_expression_log2TPM': depmap_expression.get(broad, np.nan),
            'ERBB2_absolute_CN': depmap_cn.get(broad, np.nan),
        })
    table = pd.DataFrame(records).set_index('SIDM')
    table.to_csv(OUT / 'sanger_breast_erbb2.csv')

    valid = table.dropna(subset=['ERBB2_fitness', 'ERBB2_expression_log2TPM'])
    rho, pvalue = stats.spearmanr(valid.ERBB2_expression_log2TPM, valid.ERBB2_fitness)
    high = valid[valid.ERBB2_expression_log2TPM >= 8].ERBB2_fitness
    low = valid[valid.ERBB2_expression_log2TPM < 8].ERBB2_fitness
    mw = stats.mannwhitneyu(high, low)

    ids = valid.index
    matrix = fitness[ids]
    genes = [g for g in matrix.index if matrix.loc[g].notna().all() and matrix.loc[g].std() > 0]
    ranks = matrix.loc[genes].rank(axis=1).to_numpy(dtype=float)
    ranks -= ranks.mean(axis=1, keepdims=True)
    ranks /= ranks.std(axis=1, keepdims=True)
    y = valid.ERBB2_expression_log2TPM.rank().to_numpy(dtype=float)
    y -= y.mean()
    y /= y.std()
    correlations = (ranks @ y) / len(ids)
    order = np.argsort(correlations)
    erbb2_position = int(np.where(np.array(genes) == 'ERBB2')[0][0])
    erbb2_rank = int(np.where(order == erbb2_position)[0][0] + 1)
    top20 = [{'gene': genes[i], 'rho': float(correlations[i])} for i in order[:20]]

    result = {
        'resource': 'Sanger Project Score2 combined fitness scores, Sanger-library columns only',
        'n_breast_models_qc': len(table),
        'n_with_fitness_and_expression': len(valid),
        'spearman_expression_vs_ERBB2_fitness': {'rho': float(rho), 'p': float(pvalue)},
        'expression_high>=8': {'n': len(high), 'fitness_median': float(high.median()),
                               'values': [float(x) for x in high]},
        'expression_low<8': {'n': len(low), 'fitness_median': float(low.median()),
                             'values': [float(x) for x in low]},
        'mannwhitney_p': float(mw.pvalue),
        'genome_wide_rank_most_negative_first': erbb2_rank,
        'n_genes_tested': len(genes),
        'erbb2_genome_wide_rho': float(correlations[erbb2_position]),
        'top20': top20,
    }
    (OUT / 'sanger_erbb2_analysis.json').write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))
    print(table.sort_values('ERBB2_expression_log2TPM', ascending=False).to_string())


if __name__ == '__main__':
    main()
