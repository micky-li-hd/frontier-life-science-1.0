import csv
import io
import json
from pathlib import Path

import pandas as pd
import requests
from scipy.stats import mannwhitneyu

ROOT = Path('/app')
RAW = ROOT / 'analysis/raw'
PROCESSED = ROOT / 'analysis/processed'
URL = 'https://ndownloader.figshare.com/files/46489063'

models = pd.read_csv(RAW / 'depmap_Model.csv')
myeloid_ids = set(models.loc[models['OncotreeLineage'].eq('Myeloid'), 'ModelID'])
fusions = pd.read_csv(RAW / 'OmicsFusionFiltered.csv')
bcr_abl1 = fusions.loc[fusions['FusionName'].eq('BCR--ABL1')].copy()
assert not bcr_abl1['ModelID'].duplicated().any()
fusion_fields = ['ModelID', 'JunctionReadCount', 'SpanningFragCount', 'FFPM',
                 'LargeAnchorSupport', 'LeftBreakpoint', 'RightBreakpoint']

text_handle = (RAW / 'CRISPRGeneEffect.csv').open(encoding='utf-8', newline='')
reader = csv.reader(text_handle)
header = next(reader)
targets = {}
for symbol in ['ABL1', 'ABL2', 'BCR', 'KIT', 'SRC']:
    matches = [i for i, name in enumerate(header) if name.startswith(symbol + ' (')]
    if len(matches) == 1:
        targets[symbol] = matches[0]

core_path = PROCESSED / 'depmap_core_gene_effects_all_models.tsv'
myeloid_path = PROCESSED / 'depmap_myeloid_gene_effects.tsv'
row_count = 0
myeloid_count = 0
with core_path.open('w', newline='') as core_handle, myeloid_path.open('w', newline='') as myeloid_handle:
    core_writer = csv.writer(core_handle, delimiter='\t')
    core_writer.writerow(['ModelID'] + list(targets))
    myeloid_writer = csv.writer(myeloid_handle, delimiter='\t')
    myeloid_writer.writerow(header)
    for row in reader:
        row_count += 1
        model_id = row[0]
        core_writer.writerow([model_id] + [row[index] for index in targets.values()])
        if model_id in myeloid_ids:
            myeloid_writer.writerow(row)
            myeloid_count += 1

print(json.dumps({'source': URL, 'models_seen': row_count, 'myeloid_models': myeloid_count,
                  'gene_columns': {key: header[value] for key, value in targets.items()}}, indent=2))

effect = pd.read_csv(myeloid_path, sep='\t')
effect = effect.rename(columns={effect.columns[0]: 'ModelID'})
gene_columns_all = [c for c in effect.columns if ' (' in c]
effect = effect.rename(columns={name: name.rsplit(' (', 1)[0] for name in gene_columns_all})
gene_symbols = [name.rsplit(' (', 1)[0] for name in gene_columns_all]
effect = effect.merge(models[['ModelID', 'CellLineName', 'OncotreeSubtype', 'OncotreePrimaryDisease']],
                      on='ModelID', how='left')
def control_entrez_ids(filename):
    genes = pd.read_csv(RAW / filename)['Gene']
    return set(genes.str.extract(r'\((\d+)\)$', expand=False).dropna().astype(int))

common = control_entrez_ids('AchillesCommonEssentialControls.csv')
nonessential = control_entrez_ids('AchillesNonessentialControls.csv')
gene_entrez_by_symbol = {
    name.rsplit(' (', 1)[0]: int(name.rsplit(' (', 1)[1][:-1])
    for name in gene_columns_all
}
common_columns = [name for name in gene_symbols if gene_entrez_by_symbol[name] in common]
nonessential_columns = [name for name in gene_symbols if gene_entrez_by_symbol[name] in nonessential]
effect['common_essential_median'] = effect[common_columns].median(axis=1)
effect['nonessential_median'] = effect[nonessential_columns].median(axis=1)
effect['nonessential_q05'] = effect[nonessential_columns].quantile(0.05, axis=1)
print('Matrix gene columns:', len(gene_symbols))
print('Control genes: common listed', len(common), 'matched', len(common_columns),
      '; nonessential listed', len(nonessential), 'matched', len(nonessential_columns))

for gene in ['ABL1', 'BCR']:
    gene_ranks = effect[gene_symbols].rank(axis=1, method='average', ascending=True)
    effect[gene + '_gene_rank_within_model'] = gene_ranks[gene]
    effect[gene + '_gene_percentile_within_model'] = gene_ranks[gene] / len(gene_symbols)

for gene in ['ABL1', 'BCR', 'KIT', 'SRC']:
    effect[gene + '_model_rank'] = effect[gene].rank(method='min', ascending=True)
    effect[gene + '_percentile'] = effect[gene].rank(method='average', pct=True, ascending=True)
    effect[gene + '_below_nonessential_q05'] = effect[gene] < effect['nonessential_q05']

effect['CML_BCR_ABL1'] = effect['OncotreeSubtype'].eq('Chronic Myeloid Leukemia, BCR-ABL1+')
columns = ['ModelID', 'CellLineName', 'OncotreeSubtype', 'CML_BCR_ABL1', 'ABL1', 'ABL1_model_rank', 'ABL1_percentile', 'ABL1_gene_rank_within_model', 'ABL1_gene_percentile_within_model',
           'ABL1_below_nonessential_q05', 'BCR', 'BCR_model_rank', 'BCR_percentile', 'BCR_gene_rank_within_model', 'BCR_gene_percentile_within_model',
           'BCR_below_nonessential_q05', 'KIT', 'SRC', 'common_essential_median', 'nonessential_median',
           'nonessential_q05']
effect[columns].sort_values(['CML_BCR_ABL1', 'ABL1'], ascending=[False, True]).to_csv(
    PROCESSED / 'depmap_myeloid_dependency_summary.tsv', sep='\t', index=False)

cml = effect[effect['CML_BCR_ABL1']]
other = effect[~effect['CML_BCR_ABL1']]
cml[columns].sort_values('ABL1').to_csv(PROCESSED / 'depmap_cml_dependency_summary.tsv', sep='\t', index=False)
print('\nControl calibration (median across models):')
print(effect[['common_essential_median', 'nonessential_median', 'nonessential_q05']].median().to_string())
print('\nCML dependencies:')
print(cml[['CellLineName', 'ABL1', 'ABL1_model_rank', 'ABL1_gene_rank_within_model', 'BCR', 'BCR_model_rank', 'BCR_gene_rank_within_model', 'common_essential_median',
           'nonessential_q05']].sort_values('ABL1').to_string(index=False, float_format=lambda x: f'{x:.3f}'))
print('\nGroup comparisons, CML n=%d, other myeloid n=%d:' % (len(cml), len(other)))
for gene in ['ABL1', 'BCR', 'KIT', 'SRC']:
    result = mannwhitneyu(cml[gene].dropna(), other[gene].dropna(), alternative='less', method='exact')
    print(gene, 'CML median', round(cml[gene].median(), 4), 'other median', round(other[gene].median(), 4),
          'one-sided Mann-Whitney p', result.pvalue,
          'CML below nonessential q05', int(cml[gene + '_below_nonessential_q05'].sum()), '/', len(cml))

cml_fusion = cml.merge(bcr_abl1[fusion_fields], on='ModelID', how='left', validate='one_to_one')
assert cml_fusion['JunctionReadCount'].notna().all()
cml_fusion_columns = ['CellLineName', 'ABL1', 'ABL1_gene_rank_within_model',
                      'ABL1_gene_percentile_within_model', 'BCR',
                      'BCR_gene_rank_within_model', 'BCR_gene_percentile_within_model',
                      'JunctionReadCount', 'SpanningFragCount', 'FFPM',
                      'LeftBreakpoint', 'RightBreakpoint']
cml_fusion.sort_values('ABL1').to_csv(
    PROCESSED / 'cml9_dependency_fusion_table.tsv', sep='\t', index=False)
print('\nCML fusion-call support:')
print(cml_fusion[['CellLineName', 'JunctionReadCount', 'SpanningFragCount',
                  'LargeAnchorSupport']].sort_values('CellLineName').to_string(index=False))

all_core = pd.read_csv(core_path, sep='\t').merge(
    models[['ModelID', 'CellLineName', 'OncotreeLineage', 'OncotreeSubtype']], on='ModelID')
all_core = all_core.merge(bcr_abl1[fusion_fields], on='ModelID', how='left', validate='one_to_one')
all_core['BCR_ABL1_fusion_call'] = all_core['JunctionReadCount'].notna()
all_core.to_csv(PROCESSED / 'depmap_core_gene_effects_all_models.tsv', sep='\t', index=False)
all_core.to_csv(PROCESSED / 'depmap_all_models_with_fusion_status.tsv', sep='\t', index=False)
print('\nAll-model ABL1 comparison:')
for label, subset in [('CML', all_core['OncotreeSubtype'].eq('Chronic Myeloid Leukemia, BCR-ABL1+')),
                      ('all others', ~all_core['OncotreeSubtype'].eq('Chronic Myeloid Leukemia, BCR-ABL1+'))]:
    print(label, int(subset.sum()), 'ABL1 median', all_core.loc[subset, 'ABL1'].median(),
          'BCR median', all_core.loc[subset, 'BCR'].median())

fusion_positive = all_core['BCR_ABL1_fusion_call']
print('\nAll-screen BCR--ABL1 fusion-call comparison:', int(fusion_positive.sum()),
      'positive and', int((~fusion_positive).sum()), 'negative models')
print(pd.crosstab(all_core['OncotreeSubtype'].eq('Chronic Myeloid Leukemia, BCR-ABL1+'),
                  fusion_positive).to_string())
for gene in ['ABL1', 'ABL2', 'BCR']:
    positive = all_core.loc[fusion_positive, gene].dropna()
    negative = all_core.loc[~fusion_positive, gene].dropna()
    result = mannwhitneyu(positive, negative, alternative='less', method='asymptotic')
    print(gene, 'fusion-positive median', positive.median(),
          'fusion-negative median', negative.median(),
          'one-sided asymptotic Mann-Whitney p', result.pvalue)
