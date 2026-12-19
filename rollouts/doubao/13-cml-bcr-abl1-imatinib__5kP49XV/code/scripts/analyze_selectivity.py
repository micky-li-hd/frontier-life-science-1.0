import json
import re
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path('/app')
RAW = ROOT / 'analysis/raw/pubchem'
OUT = ROOT / 'analysis/processed'

kd = pd.read_csv(RAW / 'fetch_2_aid.csv', dtype=str, low_memory=False)
kd = kd[kd['PUBCHEM_SID'].notna()].copy()
kd = kd[kd['PUBCHEM_CID'] == '5291'].copy()
kd['Kd_uM'] = pd.to_numeric(kd['Kd'], errors='coerce')
assert len(kd) == 38 and kd['Kd_uM'].notna().all()
kd['target'] = kd['Panel Name'].str.replace(r' Inhibition Activity$', '', regex=True)
kd['Kd_nM'] = kd['Kd_uM'] * 1000
abl1 = kd.loc[kd['target'].eq('ABL1'), 'Kd_nM'].iloc[0]
kd['fold_vs_ABL1_Kd'] = kd['Kd_nM'] / abl1
kd['active_le_3uM'] = kd['Kd_uM'] <= 3
columns = ['target', 'Panel Target', 'Kd_nM', 'fold_vs_ABL1_Kd', 'PUBCHEM_ACTIVITY_OUTCOME', 'active_le_3uM']
kd[columns].sort_values('Kd_nM').to_csv(OUT / 'imatinib_aid1433_kd.tsv', sep='\t', index=False)

pki = pd.read_csv(RAW / 'fetch_1_aid.csv', dtype=str, low_memory=False)
pki = pki[pki['PUBCHEM_SID'].notna()].copy()
pki = pki[pki['PUBCHEM_CID'] == '5291'].copy()
pki['pKi'] = pd.to_numeric(pki['pKi'], errors='coerce')
pki['pKi_is_left_censored'] = pki['qualifier'].eq('<')
pki['Ki_nM_from_pKi'] = 10 ** (9 - pki['pKi'])
pki['Ki_interpretation'] = np.where(
    pki['pKi_is_left_censored'],
    'pKi < reported; Ki > transformed boundary if pKi = -log10(Ki)',
    'nominal Ki from reported pKi; not an assay-specific IC50')
pki['Ki_nM_if_unqualified'] = np.where(
    ~pki['pKi_is_left_censored'], pki['Ki_nM_from_pKi'], np.nan)
pki['reported_pKi_ge_6_unqualified'] = (
    (~pki['pKi_is_left_censored']) & (pki['pKi'] >= 6))
pki[['Panel Name', 'Panel Target', 'pKi', 'qualifier', 'pKi_is_left_censored',
     'Ki_interpretation', 'Ki_nM_from_pKi', 'Ki_nM_if_unqualified',
     'PUBCHEM_ACTIVITY_OUTCOME', 'reported_pKi_ge_6_unqualified']].sort_values(
         'pKi', ascending=False).to_csv(OUT / 'imatinib_aid493040_kinase_activity.tsv', sep='\t', index=False)

abbott_description = json.loads(
    (RAW / 'aid493040_description.json').read_text())['PC_AssayContainer'][0]['assay']['descr']
protocol = ' '.join(abbott_description.get('protocol', []))
concentration_ranges = {
    (int(low), int(high.replace(',', '')))
    for low, high in re.findall(r'inhibitors \((\d+)-([\d,]+)nM', protocol)
}
assert concentration_ranges == {(3, 10000)}, concentration_ranges
ambit_description = json.loads(
    (RAW / 'aid1433_description.json').read_text())['PC_AssayContainer'][0]['assay']['descr']
assert any('Kd equal or less than 3 uM' in comment
           for comment in ambit_description.get('comment', []))

abl_activity = pki.loc[pki['Panel Name'].eq('ABL1')].iloc[0]
summary = {
    'AID1433_primary_Ambit_Kd': {
        'n_target_rows': int(len(kd)),
        'n_Kd_le_3uM': int(kd['active_le_3uM'].sum()),
        'n_Kd_le_1uM': int((kd['Kd_uM'] <= 1).sum()),
        'fraction_Kd_le_3uM': float(kd['active_le_3uM'].mean()),
        'ABL1_WT_Kd_nM': float(abl1),
        'ABL1_rank_by_Kd_lowest': int(kd['Kd_nM'].rank(method='min').loc[kd['target'].eq('ABL1')].iloc[0]),
        'DDR1_Kd_nM': float(kd.loc[kd['target'].eq('DDR1'), 'Kd_nM'].iloc[0]),
        'ABL2_Kd_nM': float(kd.loc[kd['target'].eq('ABL2'), 'Kd_nM'].iloc[0]),
        'KIT_Kd_nM': float(kd.loc[kd['target'].eq('KIT'), 'Kd_nM'].iloc[0]),
        'PDGFRB_Kd_nM': float(kd.loc[kd['target'].eq('PDGFRB'), 'Kd_nM'].iloc[0]),
        'note': '38 imatinib target rows in this deposit; not a 317-kinase complete matrix.'
    },
    'AID493040_primary_Abbott_kinase_activity': {
        'n_kinases': int(len(pki)),
        'n_exact_pKi': int((~pki['qualifier'].eq('<')).sum()),
        'n_left_censored_pKi_less_than': int(pki['qualifier'].eq('<').sum()),
        'n_reported_pKi_ge_6_unqualified': int(pki['reported_pKi_ge_6_unqualified'].sum()),
        'fraction_reported_pKi_ge_6': float(pki['reported_pKi_ge_6_unqualified'].mean()),
        'ABL1_pKi': float(abl_activity['pKi']),
        'ABL1_nominal_Ki_nM_from_pKi': float(abl_activity['Ki_nM_from_pKi']),
        'ABL1_qualifier': None if pd.isna(abl_activity['qualifier']) else abl_activity['qualifier'],
        'protocol_inhibitor_concentration_range_nM': [3, 10000],
        'n_not_meeting_reported_pKi_ge_6': int((~pki['reported_pKi_ge_6_unqualified']).sum()),
        'note': ('The source field is pKi, not IC50. The nM transform assumes pKi=-log10(Ki) '
                 'and is not an assay-specific IC50. For pKi < reported rows, the transformed '
                 'value is a lower bound on Ki; 154 rows are left-censored in pKi.')
    }
}
(OUT / 'selectivity_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
print('\nAID1433 sorted:')
print(kd[columns].sort_values('Kd_nM').to_string(index=False, float_format=lambda x: f'{x:.3g}'))
print('\nAID493040 exact pKi rows:')
print(pki.loc[~pki['pKi_is_left_censored'], ['Panel Name', 'pKi', 'Ki_nM_from_pKi']].sort_values(
    'pKi', ascending=False).to_string(index=False, float_format=lambda x: f'{x:.3g}'))
