import gzip
import json
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.power import TTestIndPower

ROOT = Path('/app/analysis')
DATA = ROOT / 'data'
TABLES = ROOT / 'tables'
RESULTS = ROOT / 'results'


def group_summary(data, mask):
    case = data.loc[mask, 'PRMT5_Effect'].astype(float)
    control = data.loc[~mask, 'PRMT5_Effect'].astype(float)
    difference = case.mean() - control.mean()
    standard_error = np.sqrt(case.var(ddof=1) / len(case) + control.var(ddof=1) / len(control))
    case_component = case.var(ddof=1) / len(case)
    control_component = control.var(ddof=1) / len(control)
    degrees_freedom = (case_component + control_component) ** 2 / (
        case_component ** 2 / (len(case) - 1) + control_component ** 2 / (len(control) - 1)
    )
    critical = stats.t.ppf(0.975, degrees_freedom)
    pooled_sd = np.sqrt(
        ((len(case) - 1) * case.var(ddof=1) + (len(control) - 1) * control.var(ddof=1))
        / (len(case) + len(control) - 2)
    )
    power = TTestIndPower()
    return {
        'n_case': len(case),
        'n_control': len(control),
        'case_mean': case.mean(),
        'control_mean': control.mean(),
        'difference_case_minus_control': difference,
        'welch_p': stats.ttest_ind(case, control, equal_var=False).pvalue,
        'mannwhitney_p': stats.mannwhitneyu(case, control, alternative='two-sided').pvalue,
        'welch_95ci_low': difference - critical * standard_error,
        'welch_95ci_high': difference + critical * standard_error,
        'pooled_sd': pooled_sd,
        'equal_n_per_group_for_80pct_power_delta_0.5': power.solve_power(
            effect_size=0.5 / pooled_sd, alpha=0.05, power=0.8, ratio=1
        ),
        'equal_n_per_group_for_80pct_power_delta_0.75': power.solve_power(
            effect_size=0.75 / pooled_sd, alpha=0.05, power=0.8, ratio=1
        ),
        'minimum_detectable_delta_80pct_power_actual_allocation': (
            power.solve_power(
                effect_size=None, nobs1=len(case), alpha=0.05, power=0.8,
                ratio=len(control) / len(case),
            ) * pooled_sd
        ),
    }


breast = pd.read_csv(TABLES / 'depmap_breast_integrated_final.csv')
model = pd.read_csv(DATA / 'DepMap24Q2_Model.csv', usecols=['ModelID', 'CCLEName'])
breast = breast.merge(model, on='ModelID', how='left')
effect = breast[breast.PRMT5_Effect.notna() & breast.ESR1.notna()].copy()
er = effect[effect.ESR1 >= 3.0].copy()
er['RB1_low_median'] = er.RB1 < er.RB1.median()

audit = {'depmap': {
    'breast_models_in_metadata': len(breast),
    'breast_with_esr1_expression': int(breast.ESR1.notna().sum()),
    'breast_with_prmt5_effect': int(breast.PRMT5_Effect.notna().sum()),
    'analyzed_with_esr1_and_prmt5_effect': len(effect),
    'esr1_high_all_expression': int((breast.ESR1 >= 3.0).sum()),
    'esr1_high_with_prmt5_effect': len(er),
    'strict_rb1_loss_all_breast': int(breast.RB1_strict_loss.sum()),
    'strict_rb1_loss_esr1_high_all_expression': int(
        ((breast.ESR1 >= 3.0) & breast.RB1_strict_loss).sum()
    ),
    'strict_rb1_loss_analyzed': int(effect.RB1_strict_loss.sum()),
    'strict_rb1_loss_esr1_high_analyzed': int(er.RB1_strict_loss.sum()),
    'any_relative_rb1_loss_esr1_high_analyzed': int(
        er.RB1_any_relative_loss.fillna(False).sum()
    ),
    'strict_loss_models': breast.loc[
        breast.RB1_strict_loss,
        ['CellLineName', 'ESR1', 'RB1', 'RB1_mut', 'RB1_cn_min', 'PRMT5_Effect'],
    ].to_dict('records'),
    'er_high_models': breast.loc[
        breast.ESR1 >= 3.0,
        ['CellLineName', 'ESR1', 'RB1', 'RB1_mut', 'RB1_cn_min', 'PRMT5_Effect'],
    ].sort_values('ESR1', ascending=False).to_dict('records'),
    'er_high_rb1_median_low': group_summary(er, er.RB1_low_median),
    'er_high_any_relative_loss': group_summary(
        er, er.RB1_any_relative_loss.fillna(False).astype(bool)
    ),
    'all_breast_strict_loss': group_summary(effect, effect.RB1_strict_loss),
}}

rppa = pd.read_csv(DATA / 'CCLE_RPPA_20180123.csv', index_col=0)
rppa = rppa.rename(columns={
    'Rb_Caution': 'RB_total_RPPA',
    'Rb_pS807_S811': 'RB_pS807_S811_RPPA',
})
rppa_columns = ['RB_total_RPPA', 'RB_pS807_S811_RPPA']
rppa_merged = breast.merge(rppa[rppa_columns], left_on='CCLEName', right_index=True, how='left')
rppa_effect = rppa_merged[
    rppa_merged.PRMT5_Effect.notna() & rppa_merged.RB_total_RPPA.notna()
].copy()
rppa_er = rppa_effect[rppa_effect.ESR1 >= 3.0].copy()
rppa_results = {
    'breast_with_total_RB_RPPA': int(rppa_merged.RB_total_RPPA.notna().sum()),
    'with_prmt5_effect_and_total_RB_RPPA': len(rppa_effect),
    'ER_high_with_prmt5_effect_and_total_RB_RPPA': len(rppa_er),
    'correlations': [],
}
for label, data in [('all_breast', rppa_effect), ('ER_high', rppa_er)]:
    for variable in ['RB1', 'RB_total_RPPA', 'RB_pS807_S811_RPPA']:
        complete = data[[variable, 'PRMT5_Effect']].dropna()
        if len(complete) >= 5:
            rho, pvalue = stats.spearmanr(complete[variable], complete.PRMT5_Effect)
            rppa_results['correlations'].append(
                {'group': label, 'variable': variable, 'n': len(complete), 'rho': rho, 'p': pvalue}
            )
rppa_er['RB_RPPA_low_median'] = rppa_er.RB_total_RPPA <= rppa_er.RB_total_RPPA.median()
rppa_results['ER_high_total_RB_median_split'] = group_summary(rppa_er, rppa_er.RB_RPPA_low_median)
rppa_results['ER_high_rows'] = rppa_er[
    ['CellLineName', 'RB1', 'RB_total_RPPA', 'RB_pS807_S811_RPPA', 'PRMT5_Effect']
].sort_values('RB_total_RPPA').to_dict('records')
rppa_results['strict_loss_rows'] = rppa_merged.loc[
    rppa_merged.RB1_strict_loss,
    ['CellLineName', 'ESR1', 'RB_total_RPPA', 'RB_pS807_S811_RPPA', 'PRMT5_Effect'],
].to_dict('records')
audit['rppa'] = rppa_results
rppa_merged.to_csv(TABLES / 'depmap_breast_with_rppa.csv', index=False)

raw_prmt5 = {
    'files_checked': 0,
    'transcript_rows_found': 0,
    'all_count_fields_zero_for_every_found_row': True,
    'nonzero_rows': [],
}
for folder in ['GSE236498_counts', 'GSE236499_counts']:
    for path in sorted((DATA / folder).glob('*.gz')):
        raw_prmt5['files_checked'] += 1
        with gzip.open(path, 'rt') as handle:
            for line in handle:
                if not line.startswith(('NM_006109', 'NM_001039619', 'NM_001039620')):
                    continue
                fields = line.rstrip('\n').split('\t')
                raw_prmt5['transcript_rows_found'] += 1
                values = [float(value) for value in fields[1:] if value not in ('', 'NA')]
                if any(value != 0 for value in values):
                    raw_prmt5['all_count_fields_zero_for_every_found_row'] = False
                    raw_prmt5['nonzero_rows'].append({'file': path.name, 'row': fields})
audit['geo_prmt5_raw_counts'] = raw_prmt5

entry = json.loads((DATA / 'rcsb_9mgl_entry.json').read_text())
polymer = json.loads((DATA / 'rcsb_9mgl_polymer1.json').read_text())
validation_root = ElementTree.parse(DATA / '9mgl_validation.xml').getroot()
ligand_validation = []
for element in validation_root.iter('ModelledSubgroup'):
    if element.attrib.get('resname') == 'A1BLM':
        ligand_validation.append({
            key: element.attrib.get(key) for key in ['chain', 'resnum', 'rscc', 'rsr', 'avgoccu']
        })
identity = json.loads((RESULTS / 'structure_identity_and_H4_overlap.json').read_text())
contacts = json.loads((TABLES / '9mgl_pemrametostat_contacts.json').read_text())
audit['structure'] = {
    'pdb_id': '9MGL',
    'method': entry['rcsb_entry_info']['experimental_method'],
    'resolution_A': entry['rcsb_entry_info']['resolution_combined'][0],
    'uniprot': polymer['rcsb_polymer_entity_container_identifiers']['uniprot_ids'],
    'polymer_description': polymer['rcsb_polymer_entity']['pdbx_description'],
    'ligand_validation': ligand_validation,
    'residues_within_5A': len(contacts),
    'contact_residues': [f"{row['resname']}{row['resnum']}" for row in contacts],
    'h4_comparison': identity,
}
audit['prism'] = json.loads((RESULTS / 'prism_summary.json').read_text())
audit['splicing'] = json.loads((RESULTS / 'pemrametostat_splicing_summary.json').read_text())

(RESULTS / 'final_audit.json').write_text(json.dumps(audit, indent=2, default=float))
print(json.dumps({
    'depmap_counts': {key: value for key, value in audit['depmap'].items() if not isinstance(value, list)},
    'ER_high_RB1_median_low': audit['depmap']['er_high_rb1_median_low'],
    'ER_high_any_relative_loss': audit['depmap']['er_high_any_relative_loss'],
    'all_breast_strict_loss': audit['depmap']['all_breast_strict_loss'],
    'rppa_counts': {key: value for key, value in rppa_results.items() if key not in (
        'correlations', 'ER_high_rows', 'strict_loss_rows', 'ER_high_total_RB_median_split'
    )},
    'rppa_correlations': rppa_results['correlations'],
    'rppa_ER_high_median_split': rppa_results['ER_high_total_RB_median_split'],
    'geo_prmt5_raw_counts': raw_prmt5,
    'structure': {key: value for key, value in audit['structure'].items() if key not in (
        'contact_residues', 'h4_comparison'
    )},
}, indent=2, default=float))
