import json
from collections import Counter
from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parents[2]
tables = root / 'analysis/tables'

clinvar = pd.read_csv(tables / 'hae_trait_clinvar_parsed.tsv', sep='\t')
pathogenic = {'Pathogenic', 'Likely pathogenic', 'Pathogenic/Likely pathogenic'}
gene_rows = []
observed_genes = {g for value in clinvar.genes.dropna() for g in str(value).split(';') if g}
for gene in sorted(observed_genes | {'KLKB1', 'F11', 'SERPING1', 'F12', 'PLG', 'KNG1', 'PROC'}):
    selected = clinvar[clinvar.genes.fillna('').str.split(';').apply(lambda genes: gene in genes)]
    gene_rows.append({
        'gene': gene,
        'hae_phenotype_records': len(selected),
        'p_lp_records': selected.classification.isin(pathogenic).sum(),
    })
gene_counts = pd.DataFrame(gene_rows).sort_values(
    ['hae_phenotype_records', 'p_lp_records', 'gene'], ascending=[False, False, True]
)
gene_counts.to_csv(tables / 'hae_clinvar_gene_counts.tsv', sep='\t', index=False)

studies = json.loads((root / 'data/raw/ctgov_lanadelumab_studies.json').read_text())['studies']
enrollment_rows = []
for study in studies:
    protocol = study['protocolSection']
    nct = protocol['identificationModule']['nctId']
    if nct not in {'NCT02586805', 'NCT04206605'}:
        continue
    flow = study.get('resultsSection', {}).get('participantFlowModule', {})
    started = next((p for p in flow.get('periods', []) if p.get('title') == 'Overall Study'), {}).get('milestones', [])
    started_milestone = next((m for m in started if m.get('type') == 'STARTED'), {})
    by_group = {a['groupId']: int(a['numSubjects']) for a in started_milestone.get('achievements', [])}
    enrollment = protocol.get('designModule', {}).get('enrollmentInfo', {})
    enrollment_rows.append({
        'nct': nct,
        'protocol_enrollment_count': enrollment.get('count'),
        'enrollment_type': enrollment.get('type'),
        'started_or_treated_n_sum': sum(by_group.values()),
        'started_by_group': ';'.join(f'{k}:{v}' for k, v in sorted(by_group.items())),
        'pre_assignment_details': flow.get('preAssignmentDetails', ''),
    })
pd.DataFrame(enrollment_rows).to_csv(tables / 'trial_enrollment_audit.tsv', sep='\t', index=False)

outcomes = pd.read_csv(tables / 'trial_attack_outcomes.tsv', sep='\t')
analyses = pd.read_csv(tables / 'trial_attack_analyses.tsv', sep='\t')
primary = outcomes[(outcomes.nct == 'NCT02586805') & (outcomes.outcome_index == 0)].copy()
primary['value'] = primary.value.astype(float)
placebo_rate = primary.loc[primary.group_id == 'OG000', 'value'].iloc[0]
derived = []
for row in primary.itertuples():
    analysis = analyses[(analyses.nct == 'NCT02586805') & (analyses.outcome_index == 0)
                        & (analyses.group_ids.fillna('').str.endswith(row.group_id))]
    posted = analysis.iloc[0] if len(analysis) else None
    rate_ratio = row.value / placebo_rate
    derived.append({
        'group_id': row.group_id,
        'group': row.group,
        'n': row.n,
        'ls_mean_attacks_per_4_weeks': row.value,
        'derived_rate_ratio_vs_placebo': rate_ratio,
        'derived_reduction_percent': 100 * (1 - rate_ratio),
        'posted_percent_change': None if posted is None else posted.param_value,
        'posted_p_value': None if posted is None else posted.p,
    })
pd.DataFrame(derived).to_csv(tables / 'help_primary_derived.tsv', sep='\t', index=False)

gwas_rows = []
gwas_files = {
    'disease_trait_hereditary_angioedema': root / 'data/raw/gwas_studies_hae.json',
    'disease_trait_angioedema': root / 'data/raw/gwas_studies_angioedema.json',
    'efo_trait_angioedema': root / 'data/raw/gwas_controls/angioedema_efo.json',
    'efo_trait_hereditary_angioedema': root / 'data/raw/gwas_controls/hereditary_angioedema_efo.json',
    'positive_control_celiac': root / 'data/raw/gwas_controls/positive_celiac.json',
    'all_studies_positive_control': root / 'data/raw/gwas_controls/all.json',
}
for extra_path in sorted((root / 'data/raw/gwas_controls').glob('studies_*.json')):
    gwas_files[extra_path.stem] = extra_path
for extra_name in ['angioedema_mondo_exact', 'angioedema_descendants', 'efo_c1_inhibitor_deficiency']:
    extra_path = root / f'data/raw/gwas_controls/{extra_name}.json'
    if extra_path.exists():
        gwas_files[extra_name] = extra_path
for query, path in gwas_files.items():
    data = json.loads(path.read_text())
    embedded = data.get('_embedded', {}).get('studies', [])
    gwas_rows.append({
        'query': query,
        'total_elements': data.get('page', {}).get('totalElements'),
        'studies_returned': len(embedded),
        'full_stats_among_returned': sum(bool(s.get('full_summary_stats_available')) for s in embedded),
        'accessions': ';'.join(s.get('accession_id', '') for s in embedded),
    })
pd.DataFrame(gwas_rows).to_csv(tables / 'gwas_search_audit.tsv', sep='\t', index=False)

angioedema = json.loads((root / 'data/raw/gwas_controls/angioedema_efo.json').read_text())
study_rows = [{
    'accession_id': s.get('accession_id'),
    'disease_trait': s.get('disease_trait'),
    'initial_sample_size': s.get('initial_sample_size'),
    'full_summary_stats_available': s.get('full_summary_stats_available'),
} for s in angioedema.get('_embedded', {}).get('studies', [])]
pd.DataFrame(study_rows).to_csv(tables / 'gwas_angioedema_efo_studies.tsv', sep='\t', index=False)

print('ClinVar selected gene counts:')
print(gene_counts[gene_counts.gene.isin(['SERPING1', 'F12', 'PLG', 'KNG1', 'PROC', 'KLKB1', 'F11'])].to_string(index=False))
print('\nTrial enrollment:')
print(pd.DataFrame(enrollment_rows)[['nct', 'protocol_enrollment_count', 'started_or_treated_n_sum', 'started_by_group']].to_string(index=False))
print('\nHELP derived:')
print(pd.DataFrame(derived).to_string(index=False))
print('\nGWAS audit:')
print(pd.DataFrame(gwas_rows)[['query', 'total_elements', 'studies_returned', 'full_stats_among_returned']].to_string(index=False))
