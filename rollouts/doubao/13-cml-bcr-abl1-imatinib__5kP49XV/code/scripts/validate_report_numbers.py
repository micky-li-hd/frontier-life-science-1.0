import json
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path('/app')
source = pd.read_csv(ROOT / 'analysis/raw/CRISPRGeneEffect.csv',
                     usecols=['Unnamed: 0', 'ABL1 (25)', 'BCR (613)', 'KIT (3815)', 'SRC (6714)'])
source = source.rename(columns={'Unnamed: 0': 'ModelID', 'ABL1 (25)': 'ABL1_source',
                                'BCR (613)': 'BCR_source', 'KIT (3815)': 'KIT_source',
                                'SRC (6714)': 'SRC_source'})
old = pd.read_csv(ROOT / 'analysis/processed/depmap_all_models_with_fusion_status.tsv', sep='\t')
merged = old.merge(source, on='ModelID')
for gene in ['ABL1', 'BCR', 'KIT', 'SRC']:
    difference = (merged[gene] - merged[gene + '_source']).abs().max()
    print(gene, 'max_abs_difference', difference)
    assert difference < 1e-10

kd = pd.read_csv(ROOT / 'analysis/processed/imatinib_aid1433_kd.tsv', sep='\t')
print('AID1433 n', len(kd), 'Kd<=1000nM', int((kd.Kd_nM <= 1000).sum()),
      'Kd<=3000nM', int((kd.Kd_nM <= 3000).sum()))

candidates = pd.read_csv(ROOT / 'analysis/processed/primary_fusion_candidate_alignments.tsv', sep='\t')
bcr_offsets = [23289621 - 23179704, 23290413 - 23179704]
abl_offset = 130854064 - 130713043
if len(candidates):
    candidates['BCR_distance_to_nearest_recurrent_breakpoint'] = candidates.apply(
        lambda row: min(abs(row.BCR_tstart - x) for x in bcr_offsets), axis=1)
    candidates['ABL1_distance_to_recurrent_breakpoint'] = abs(candidates.ABL1_tstart - abl_offset)
    candidates.to_csv(ROOT / 'analysis/processed/primary_candidate_breakpoint_distances.tsv', sep='\t', index=False)
    print('candidate rows', len(candidates),
          'minimum BCR breakpoint distance', candidates.BCR_distance_to_nearest_recurrent_breakpoint.min(),
          'minimum ABL1 breakpoint distance', candidates.ABL1_distance_to_recurrent_breakpoint.min())

geometry = pd.read_csv(ROOT / 'analysis/processed/abl_DFG_geometry.tsv', sep='\t')
comparison = geometry[geometry.comparison.notna()]
print(comparison[['comparison', 'residue_atom', 'displacement_A']].to_string(index=False))

synthetic_targets = defaultdict(set)
for line in (ROOT / 'analysis/processed/synthetic_junctions.paf').read_text().splitlines():
    fields = line.split('\t')
    synthetic_targets[fields[0]].add(fields[5])
synthetic_both = sum({'BCR', 'ABL1'}.issubset(targets) for targets in synthetic_targets.values())
print('synthetic junctions with both gene alignments', synthetic_both, '/', len(synthetic_targets))
assert len(synthetic_targets) == 20 and synthetic_both == 20

cdna = pd.read_csv(ROOT / 'analysis/processed/primary_cdna_fusion_summary.tsv', sep='\t')
genomic = pd.read_csv(ROOT / 'analysis/processed/primary_fusion_search_summary.tsv', sep='\t')
print('primary cDNA cells', len(cdna), 'split reads', int(cdna.cross_gene_split_reads.sum()),
      'mate pairs', int(cdna.cross_gene_mate_pairs.sum()))
print('primary genomic cells', len(genomic), 'split reads', int(genomic.cross_gene_split_reads.sum()))
assert len(cdna) == 12 and cdna.cross_gene_split_reads.sum() == 0
assert cdna.cross_gene_mate_pairs.sum() == 1
assert len(genomic) == 5 and genomic.cross_gene_split_reads.sum() == 0

k562 = json.loads((ROOT / 'analysis/processed/k562_perturbation_summary.json').read_text())
by_label = {row['label']: row for row in k562['comparisons']}
assert by_label['wt_imatinib_vs_dmso']['q_lt_0.05'] == 2106
assert by_label['t315i_imatinib_vs_dmso']['q_lt_0.05'] == 0
print('K562 imatinib q<0.05: WT', by_label['wt_imatinib_vs_dmso']['q_lt_0.05'],
      'T315I', by_label['t315i_imatinib_vs_dmso']['q_lt_0.05'],
      'Spearman', k562['spearman_wt_vs_t315i_imatinib_log2fc'])

activity = pd.read_csv(ROOT / 'analysis/processed/imatinib_aid493040_kinase_activity.tsv', sep='\t')
assert len(activity) == 165
assert int(activity.pKi_is_left_censored.sum()) == 154
assert int(activity.reported_pKi_ge_6_unqualified.sum()) == 8
assert (activity.loc[activity.pKi_is_left_censored, 'pKi'] <= 6).all()
assert abs(activity.loc[activity['Panel Name'].eq('ABL1'), 'pKi'].iloc[0] - 7.3) < 1e-12
assert 'boundary_IC50_nM' not in activity.columns
print('AID493040 n', len(activity), 'censored', int(activity.pKi_is_left_censored.sum()),
      'unqualified pKi>=6', int(activity.reported_pKi_ge_6_unqualified.sum()))

provenance = json.loads((ROOT / 'analysis/processed/abl_structure_provenance.json').read_text())
assert provenance['dbrefs'][0]['accession'] == 'P00520'
assert provenance['same_position_identity_229_515']['matches'] == 284
print('1IEP species accession', provenance['dbrefs'][0]['accession'],
      'human/mouse matches', provenance['same_position_identity_229_515']['matches'], '/ 287')

report = (ROOT / 'proof/report.md').read_text()
assert len(report.encode()) > 200
assert 'TODO' not in report and 'TBD' not in report
assert 'IC50 (nM, calculated' not in report
assert 'The genomic search covered approximately' not in report
print('report bytes', len(report.encode()), '; no placeholders or obsolete IC50 table heading')
print('validation OK')
