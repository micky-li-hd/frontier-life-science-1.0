#!/usr/bin/env python3
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path('/app')
P = ROOT/'analysis/processed'
key = {}

tg = pd.read_csv(P/'tg_human_cells_with_panel.tsv.gz', sep='\t')
tg['hrh1_pos'] = tg['HRH1'] > 0
key['tg'] = {
    'n_nuclei': int(len(tg)),
    'n_neurons': int(tg['neuron'].sum()),
    'HRH1_counts': float(tg['HRH1'].sum()),
    'HRH1_positive_all': int(tg.hrh1_pos.sum()),
    'HRH1_fraction_all': float(tg.hrh1_pos.mean()),
    'HRH1_positive_neurons': int((tg.hrh1_pos & tg.neuron).sum()),
    'HRH1_fraction_neurons': float(tg.loc[tg.neuron, 'hrh1_pos'].mean()),
    'HRH1_positive_nonneurons': int((tg.hrh1_pos & ~tg.neuron).sum()),
    'HRH1_fraction_nonneurons': float(tg.loc[~tg.neuron, 'hrh1_pos'].mean()),
    'by_donor': [],
    'by_subtype': [],
    'HRH1_positive_neuron_markers': {},
}
for (donor, neuron), g in tg.groupby(['donor', 'neuron']):
    key['tg']['by_donor'].append({'donor': str(donor), 'neuron': bool(neuron), 'n': int(len(g)),
                                  'positive': int(g.hrh1_pos.sum()), 'fraction': float(g.hrh1_pos.mean())})
for subtype, g in tg.groupby('subtype'):
    if len(g) >= 100:
        key['tg']['by_subtype'].append({'subtype': subtype, 'class': str(g['class'].iloc[0]), 'n': int(len(g)),
                                        'positive': int(g.hrh1_pos.sum()), 'fraction': float(g.hrh1_pos.mean())})
posn = tg[tg.hrh1_pos & tg.neuron]
for gene in ['TRPV1','TRPA1','RET','CALCA']:
    key['tg']['HRH1_positive_neuron_markers'][gene] = int((posn[gene] > 0).sum())
vasc = tg[tg['subtype'].eq('Vascular')]
key['tg']['vascular'] = {'n': int(len(vasc)), 'positive': int(vasc.hrh1_pos.sum()),
                         'fraction': float(vasc.hrh1_pos.mean()),
                         'markers': {g: int(((vasc.HRH1 > 0) & (vasc[g] > 0)).sum())
                                     for g in ['PECAM1','VWF','CLDN5','FLT1']}}

ec = pd.read_csv(P/'nasal_vascular_cells_panel.tsv.gz', sep='\t')
ec['hrh1_pos'] = ec.HRH1 > 0
key['human_nasal_ec'] = {
    'n': int(len(ec)), 'HRH1_positive': int(ec.hrh1_pos.sum()),
    'HRH1_fraction': float(ec.hrh1_pos.mean()),
    'HRH1_gt_0.25': int((ec.HRH1 > .25).sum()),
    'HRH1_gt_0.5': int((ec.HRH1 > .5).sum()),
    'HRH1_gt_1': int((ec.HRH1 > 1).sum()),
    'HRH2_positive': int((ec.HRH2 > 0).sum()),
    'HRH4_positive': int((ec.HRH4 > 0).sum()),
    'PTPRC_positive': int((ec.PTPRC > 0).sum()),
    'by_donor': [], 'codetection': {},
}
for donor, g in ec.groupby('donor'):
    key['human_nasal_ec']['by_donor'].append({'donor': donor, 'n': int(len(g)),
        'positive': int(g.hrh1_pos.sum()), 'fraction': float(g.hrh1_pos.mean()),
        'gt_0.5': int((g.HRH1 > .5).sum())})
for gene in ['PECAM1','VWF','CLDN5','FLT1','EGFL7','RAMP2']:
    n = int(((ec.HRH1 > 0) & (ec[gene] > 0)).sum())
    key['human_nasal_ec']['codetection'][gene] = {'n': n, 'fraction_of_HRH1_positive': n/int(ec.hrh1_pos.sum())}

mouse = pd.read_csv(P/'nasal_ec_mouse_cells_panel.tsv.gz', sep='\t')
mouse['hrh1_pos'] = mouse.HRH1 > 0
key['mouse_nasal_ec'] = {'n': int(len(mouse)), 'by_condition': []}
for donor, g in mouse.groupby('donor'):
    key['mouse_nasal_ec']['by_condition'].append({'condition': donor, 'n': int(len(g)),
        'HRH1_positive': int(g.hrh1_pos.sum()), 'fraction': float(g.hrh1_pos.mean()),
        'PTPRC_positive': int((g.PTPRC > 0).sum())})

nasal = json.loads((P/'nasal_summary.json').read_text())
key['nasal_turbinate'] = {'n': nasal['n_cells'], 'all': nasal['all'],
                          'endothelial_like': nasal['endothelial_like'],
                          'neural_like': nasal['neural_like'], 'by_subject': nasal['by_subject']}

drug = json.loads((P/'drug_evidence_summary.json').read_text())
key['drug'] = {
    'assays': {r['assay_group_name']: {'prefix': r['summarized prefix'], 'IC50_uM': r['summarized IC50'],
                                       'n_crc_summarized': r['N CRC summarized'], 'n_crc_total': r['N CRC total']}
               for r in drug['spd_assays']},
    'reference_cmax_ng_ml': drug['measured_pk']['reference_cmax_ng_ml'],
    'reference_total_cmax_nM': drug['measured_pk']['reference_total_cmax_nM'],
    'test_cmax_ng_ml': drug['measured_pk']['test_cmax_ng_ml'],
    'fup_httk': drug['unbound_fraction_sensitivity']['httk_human_measured_value'],
    'fup_spd': drug['unbound_fraction_sensitivity']['spd_implied_fraction_unbound'],
    'reference_ratios': drug['exposure_activity_ratios']['reference'],
    'cross_assay_checks': drug['cross_assay_checks'],
}

ct = pd.read_csv(P/'ctgov_NCT02402465_outcomes.tsv', sep='\t')
key['ctgov_NCT02402465'] = {'enrollment': 22, 'descriptive_Dymista_minus_fluticasone': []}
for outcome in ['Sneezes After Allergen Challenge', 'Total Nasal Symptom Score',
                'Change From Baseline Response in Albumin Levels in Nasal Lavage Following Each Challenge']:
    x = ct[ct.outcome.eq(outcome)].copy()
    x['value'] = pd.to_numeric(x.mean_or_median, errors='coerce')
    for period, g in x.groupby('period'):
        vals = dict(zip(g.group, g.value))
        if 'Dymista (Fluticasone/Azelastine)' in vals and 'Fluticasone Propionate' in vals:
            key['ctgov_NCT02402465']['descriptive_Dymista_minus_fluticasone'].append({
                'outcome': outcome, 'period': period,
                'dymista_mean': vals['Dymista (Fluticasone/Azelastine)'],
                'fluticasone_mean': vals['Fluticasone Propionate'],
                'difference': vals['Dymista (Fluticasone/Azelastine)'] - vals['Fluticasone Propionate'],
                'placebo_mean': vals.get('Placebo'),
            })

(P/'final_key_numbers.json').write_text(json.dumps(key, indent=2) + '\n')
print(json.dumps(key, indent=2))
