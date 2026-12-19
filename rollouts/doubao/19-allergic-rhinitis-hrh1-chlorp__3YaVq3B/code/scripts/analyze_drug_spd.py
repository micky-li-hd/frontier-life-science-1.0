#!/usr/bin/env python3
import json
import re
import tarfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from bs4 import BeautifulSoup

ROOT = Path('/app')
RAW = ROOT / 'analysis/raw'
PROC = ROOT / 'analysis/processed'
PROC.mkdir(parents=True, exist_ok=True)

identity = json.loads((RAW / 'pubchem_2725_identity.json').read_text())['PropertyTable']['Properties'][0]
inchikey = identity['InChIKey']
mw = float(identity['MolecularWeight'])

spd = pd.read_excel(RAW / 'spd/Dataset_S1.xlsx', sheet_name='Sheet1')
# Only the original Novartis/SPD summary fields are used below. External
# ChEMBL/Subscription/DrugCentral activity columns are deliberately ignored.
drug = spd[(spd['inchi_key'] == inchikey) & (spd['name'].eq('chlorphenamine'))].copy()
assert len(drug) == 103, len(drug)
assert drug['drugcentral_struct_id'].eq(616).all()
selected_ids = [15226, 17008, 49102, 13013]
selected = drug[drug['assay_id'].isin(selected_ids)].copy()
cols = [
    'drugcentral_struct_id', 'name', 'inchi_key', 'assay_id', 'assay_group',
    'assay_group_name', 'summarized prefix', 'summarized IC50',
    'N CRC summarized', 'N CRC total', 'combined_Cmax_uM',
    'combined_free_Cmax_uM', 'cmax_margin', 'free_cmax_margin', 'RowId'
]
selected = selected[cols].sort_values('assay_id')
selected.to_csv(PROC / 'spd_chlorphenamine_selected_assays.tsv', sep='\t', index=False)

s2 = pd.read_excel(RAW / 'spd/SI_tables_release.xlsx', sheet_name='Table S2', header=2)
assay_meta = s2[s2['preferred assay ID'].isin(selected_ids)].copy()
assay_meta.to_csv(PROC / 'spd_selected_assay_metadata.tsv', sep='\t', index=False)
s1 = pd.read_excel(RAW / 'spd/SI_tables_release.xlsx', sheet_name='Table S1', header=2)
exposure_row = s1[s1['drugcentral struct id'].eq(616)].iloc[0]

# Extract the measured chlorpheniramine PK values, not article conclusions.
pk_tables = pd.read_html(RAW / 'chlorphenamine_pk_scielo_article.html')
pk_df = None
for table in pk_tables:
    flat = [' '.join(map(str, col)) for col in table.columns]
    if any('CHL' in col for col in flat) and table.astype(str).apply(
        lambda x: x.str.contains(r'Cmax \(ng/mL\)', regex=True)
    ).any().any():
        pk_df = table
        break
assert pk_df is not None
cmax_row = pk_df[pk_df.iloc[:, 0].astype(str).str.startswith('Cmax (ng/mL)')].iloc[0]
chl_cols = [i for i, col in enumerate(pk_df.columns) if 'CHL' in ' '.join(map(str, col))]
assert len(chl_cols) == 2
ref_text = str(cmax_row.iloc[chl_cols[0]])
test_text = str(cmax_row.iloc[chl_cols[1]])
ref_mean, ref_sd = map(float, re.findall(r'[0-9]+(?:\.[0-9]+)?', ref_text)[:2])
test_mean, test_sd = map(float, re.findall(r'[0-9]+(?:\.[0-9]+)?', test_text)[:2])
pk_out = pd.DataFrame([
    {'formulation': 'reference', 'Cmax_ng_mL_mean': ref_mean, 'Cmax_ng_mL_SD': ref_sd,
     'column': 'CHL R (n=154)'},
    {'formulation': 'test', 'Cmax_ng_mL_mean': test_mean, 'Cmax_ng_mL_SD': test_sd,
     'column': 'CHL T (n=77)'},
])
pk_out.to_csv(PROC / 'chlorphenamine_measured_cmax.tsv', sep='\t', index=False)

soup = BeautifulSoup((RAW / 'chlorphenamine_pk_scielo_article.html').read_text(encoding='utf-8', errors='replace'), 'html.parser')
article_text = ' '.join(soup.get_text(' ', strip=True).split())
needle = 'plasma concentration-time profiles of 77 healthy volunteers'
pos = article_text.lower().find(needle)
assert pos >= 0
dose_sentence = article_text[pos:pos + 650]
(PROC / 'chlorphenamine_pk_dose_excerpt.txt').write_text(dose_sentence + '\n')

# HTTK physical/in-vitro table: preserve its own parameter label and value.
with tarfile.open(RAW / 'httk_3.0.1.tar.gz') as tar:
    payload = tar.extractfile('httk/data/Tables.RData').read()
rdata_path = Path('/tmp/httk_Tables.RData')
rdata_path.write_bytes(payload)
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    import rdata
    tables = rdata.conversion.convert(rdata.parser.parse_file(rdata_path))
phys = tables['chem.physical_and_invitro.data']
chem = phys['chemicals']
syn = phys['synonyms']
invitro = phys['invitrotk']
chem_id = int(syn.loc[syn['synonym_text'].eq('chlorpheniramine'), 'chem_id_fk'].iloc[0])
httk_chem = chem[chem['chem_id'].eq(chem_id)]
httk_fup = invitro[(invitro['chem_id_fk'].astype(int).eq(chem_id)) &
                   (invitro['parameter'].eq('Funbound.plasma')) &
                   (invitro['species'].eq('Human'))].copy()
httk_fup.to_csv(PROC / 'httk_chlorpheniramine_human_fup.tsv', sep='\t', index=False)
assert len(httk_fup) == 1
fup_httk = float(httk_fup['value'].iloc[0])
ppb_spd_percent = float(exposure_row['PPB %'])
fup_spd = 1.0 - ppb_spd_percent / 100.0

lookup = selected.set_index('assay_group_name')
def value(name):
    return float(lookup.loc[name, 'summarized IC50'])

antagonist = value('HRH1 antagonist')
binding = value('HRH1 Binding')
agonist_cutoff = value('HRH1 agonist')
hrh2_binding = value('HRH2 Binding')

def nm(ng_ml):
    return ng_ml * 1000.0 / mw

ref_total_nm = nm(ref_mean)
test_total_nm = nm(test_mean)
result = {
    'identity': {'pubchem_cid': identity['CID'], 'inchikey': inchikey,
                 'molecular_weight_g_mol': mw, 'spd_name': 'chlorphenamine',
                 'spd_drugcentral_id': 616, 'spd_rows_for_identity': len(drug)},
    'spd_assays': selected.to_dict(orient='records'),
    'assay_formats': assay_meta[['preferred assay ID', 'assay name', 'Event', 'Format', 'Mode',
                                 'Readout', 'Technology', 'EntrezGeneID',
                                 'EntrezGeneSymbol', 'Protein/Target/Species']].to_dict(orient='records'),
    'measured_pk': {
        'source_table': 'CHL columns of Cmax row; R n=154, T n=77',
        'reference_cmax_ng_ml': ref_mean,
        'reference_cmax_sd': ref_sd,
        'test_cmax_ng_ml': test_mean,
        'test_cmax_sd': test_sd,
        'dose_methods_excerpt': dose_sentence,
        'conversion_assumption': 'Plasma concentrations are chlorpheniramine free-base equivalents; no salt correction.',
        'reference_total_cmax_nM': ref_total_nm,
        'test_total_cmax_nM': test_total_nm,
    },
    'unbound_fraction_sensitivity': {
        'httk_label': 'Funbound.plasma',
        'httk_human_measured_value': fup_httk,
        'spd_ppb_percent': ppb_spd_percent,
        'spd_implied_fraction_unbound': fup_spd,
        'note': 'The two sources give inconsistent unbound fractions; both are retained as a sensitivity range rather than averaged.'
    },
    'exposure_activity_ratios': {},
    'cross_assay_checks': {
        'binding_over_antagonist_IC50': binding / antagonist,
        'antagonist_over_binding_IC50': antagonist / binding,
        'agonist_reporting_prefix': str(lookup.loc['HRH1 agonist', 'summarized prefix']),
        'agonist_cutoff_uM': agonist_cutoff,
        'hrh2_binding_IC50_uM': hrh2_binding,
        'hrh2_over_hrh1_binding_IC50': hrh2_binding / binding,
    }
}
for label, total_nm in [('reference', ref_total_nm), ('test', test_total_nm)]:
    result['exposure_activity_ratios'][label] = {
        'total_Cmax_over_HRH1_binding_IC50': total_nm / (binding * 1000),
        'total_Cmax_over_HRH1_antagonist_IC50': total_nm / (antagonist * 1000),
        'unbound_Cmax_nM_using_spd_fup': total_nm * fup_spd,
        'unbound_Cmax_nM_using_httk_fup': total_nm * fup_httk,
        'unbound_Cmax_over_binding_IC50_using_spd_fup': total_nm * fup_spd / (binding * 1000),
        'unbound_Cmax_over_antagonist_IC50_using_spd_fup': total_nm * fup_spd / (antagonist * 1000),
        'unbound_Cmax_over_binding_IC50_using_httk_fup': total_nm * fup_httk / (binding * 1000),
        'unbound_Cmax_over_antagonist_IC50_using_httk_fup': total_nm * fup_httk / (antagonist * 1000),
    }

(PROC / 'drug_evidence_summary.json').write_text(json.dumps(result, indent=2, default=str) + '\n')
print('Selected SPD rows:')
print(selected[['assay_id', 'assay_group_name', 'summarized prefix', 'summarized IC50',
                'N CRC summarized', 'N CRC total']].to_string(index=False))
print('\nAssay formats:')
print(result['assay_formats'])
print('\nPK:', pk_out.to_dict(orient='records'))
print('Dose excerpt:', dose_sentence)
print('HTTK fup:', fup_httk, 'SPD PPB%:', ppb_spd_percent, 'SPD fup:', fup_spd)
print(json.dumps(result['exposure_activity_ratios'], indent=2))
print(json.dumps(result['cross_assay_checks'], indent=2))
