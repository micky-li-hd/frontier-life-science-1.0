#!/usr/bin/env python3
import csv
import json

from scipy import stats

from bulk_analysis import DATA, OUT, read_series


GENES = ['COL1A2', 'COL3A1', 'FN1', 'ACTA2', 'TAGLN', 'CTHRC1', 'MMP7', 'DCN', 'LUM']


def main():
    expression, metadata, _, _ = read_series(DATA / 'GSE47460-GPL14550_series_matrix.txt.gz')
    probes_by_symbol = {}
    with open(DATA / 'GPL14550.soft', errors='replace') as platform:
        for line in platform:
            if line.startswith('!platform_table_begin'):
                break
        reader = csv.reader(platform, delimiter='\t')
        header = next(reader)
        symbol_index = header.index('GENE_SYMBOL')
        for row in reader:
            if len(row) > symbol_index and row[symbol_index]:
                probes_by_symbol.setdefault(row[symbol_index], []).append(row[0])
    ipf = metadata['ild subtype'].fillna('').str.contains('2-UIP/IPF', regex=False)
    control = metadata['disease state'].eq('Control')
    groups = {
        'IPF': list(metadata.index[ipf]),
        'Control': list(metadata.index[control]),
        'All_IPF_control': list(metadata.index[ipf | control]),
    }
    results = {}
    for group_name, samples in groups.items():
        tnik = expression.loc['A_24_P350576', samples]
        group_results = {}
        for gene in GENES:
            probes = [probe for probe in probes_by_symbol[gene] if probe in expression.index]
            assert len(probes) == 1, (gene, probes)
            values = expression.loc[probes[0], samples]
            correlation = stats.spearmanr(tnik, values)
            group_results[gene] = {'rho': float(correlation.statistic), 'p': float(correlation.pvalue)}
        results[group_name] = group_results
    with open(OUT / 'GSE47460_tnik_program_correlations.json', 'w') as output_file:
        json.dump(results, output_file, indent=2)
    print(json.dumps(results['IPF'], indent=2))


if __name__ == '__main__':
    main()
