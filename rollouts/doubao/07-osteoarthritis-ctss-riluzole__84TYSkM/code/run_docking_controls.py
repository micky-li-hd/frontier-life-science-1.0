import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski

ROOT = Path('/app')
RAW = ROOT / 'analysis/raw/ligands/controls'
DOCK = ROOT / 'analysis/results/docking'
RAW.mkdir(parents=True, exist_ok=True)
MEEKO = Path('/home/agent/.local/bin/mk_prepare_ligand.py')
VINA = ROOT / 'analysis/software/vina'
names = ['naproxen', 'ketoprofen', 'lidocaine', 'prilocaine', 'propranolol', 'metoprolol', 'atenolol', 'carbamazepine', 'phenytoin', 'lamotrigine', 'sulfamethoxazole', 'sulfisoxazole', 'tinidazole', 'ornidazole', 'albendazole', 'cimetidine', 'diphenhydramine', 'chlorpheniramine', 'tolbutamide', 'chlorpropamide', 'nitrofurantoin', 'propyphenazone', 'levamisole', 'thiabendazole', '2-aminobenzothiazole', 'benzothiazole', '6-methoxy-2-benzothiazolamine', '2-(methylamino)benzothiazole', '6-nitro-1,3-benzothiazol-2-amine', '2-amino-6-chlorobenzothiazole']
records = []
session = requests.Session()
for name in names:
    path = RAW / f'{name}.sdf'
    if not path.exists():
        url = f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{requests.utils.quote(name)}/SDF?record_type=3d'
        response = session.get(url, timeout=60)
        if not response.ok:
            url = f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{requests.utils.quote(name)}/SDF?record_type=2d'
            response = session.get(url, timeout=60)
        if response.ok:
            path.write_bytes(response.content)
    if not path.exists() or path.stat().st_size == 0:
        continue
    mol = Chem.MolFromMolFile(str(path), removeHs=True)
    if mol is None:
        continue
    props = {'name': name, 'CID': mol.GetProp('PUBCHEM_CID') if mol.HasProp('PUBCHEM_CID') else None, 'heavy_atoms': mol.GetNumHeavyAtoms(), 'MW': Descriptors.MolWt(mol), 'HBD': Lipinski.NumHDonors(mol), 'HBA': Lipinski.NumHAcceptors(mol), 'rotatable_bonds': Lipinski.NumRotatableBonds(mol), 'aromatic_rings': Lipinski.NumAromaticRings(mol), 'formal_charge': Chem.GetFormalCharge(mol), 'SMILES': Chem.MolToSmiles(mol)}
    props['matched_primary'] = bool(199 <= props['MW'] <= 269 and props['HBD'] <= 2 and 1 <= props['HBA'] <= 5 and props['rotatable_bonds'] <= 5 and 1 <= props['aromatic_rings'] <= 3 and props['formal_charge'] == 0)
    records.append(props)

ril = Chem.MolFromMolFile(str(ROOT / 'analysis/raw/ligands/riluzole_pubchem_3d.sdf'), removeHs=True)
ril_props = {'name': 'riluzole', 'CID': '5070', 'heavy_atoms': ril.GetNumHeavyAtoms(), 'MW': Descriptors.MolWt(ril), 'HBD': Lipinski.NumHDonors(ril), 'HBA': Lipinski.NumHAcceptors(ril), 'rotatable_bonds': Lipinski.NumRotatableBonds(ril), 'aromatic_rings': Lipinski.NumAromaticRings(ril), 'formal_charge': Chem.GetFormalCharge(ril), 'SMILES': Chem.MolToSmiles(ril)}
controls = pd.DataFrame(records)
controls.to_csv(DOCK / 'control_ligand_properties.csv', index=False)
print('RILUZOLE', json.dumps(ril_props))
print('CONTROL MATCH COUNTS', controls.matched_primary.value_counts().to_dict())

selected = controls[controls.matched_primary].copy()
if len(selected) > 24:
    selected = selected.head(24)
analog_names = ['2-aminobenzothiazole', 'benzothiazole', '6-methoxy-2-benzothiazolamine', '2-(methylamino)benzothiazole', '6-nitro-1,3-benzothiazol-2-amine', '2-amino-6-chlorobenzothiazole']
selected = pd.concat([selected, controls[controls.name.isin(analog_names)]], ignore_index=True).drop_duplicates('name')

def prepare(name, source):
    mol = Chem.MolFromMolFile(str(source), removeHs=True)
    mol = Chem.AddHs(mol, addCoords=True)
    sdf = DOCK / f'control_{name}.sdf'
    pdbqt = DOCK / f'control_{name}.pdbqt'
    Chem.MolToMolFile(mol, str(sdf))
    result = subprocess.run([str(MEEKO), '-i', str(sdf), '-o', str(pdbqt)], capture_output=True, text=True)
    if result.returncode != 0 or not pdbqt.exists():
        return False, result.stderr[-500:] + result.stdout[-500:]
    return True, ''

results = []
for _, row in selected.iterrows():
    name = row['name']
    ok, error = prepare(name, RAW / f'{name}.sdf')
    if not ok:
        print('PREP FAILED', name, error)
        continue
    out = DOCK / f'control_{name}_out.pdbqt'
    log = DOCK / f'control_{name}_vina.log'
    command = [str(VINA), '--receptor', str(DOCK / '4P6E_receptor.pdbqt'), '--ligand', str(DOCK / f'control_{name}.pdbqt'), '--center_x', '23.898', '--center_y', '32.028', '--center_z', '15.238', '--size_x', '24', '--size_y', '24', '--size_z', '24', '--exhaustiveness', '16', '--num_modes', '10', '--energy_range', '5', '--cpu', '4', '--seed', '20261217', '--out', str(out)]
    run = subprocess.run(command, capture_output=True, text=True)
    log.write_text(run.stdout + run.stderr)
    affinity = None
    for line in run.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == '1' and parts[1].replace('.', '', 1).replace('-', '', 1).isdigit():
            affinity = float(parts[1])
            break
    results.append({'name': name, 'CID': row.CID, 'matched_primary': bool(row.matched_primary), 'MW': row.MW, 'HBD': row.HBD, 'HBA': row.HBA, 'rotatable_bonds': row.rotatable_bonds, 'aromatic_rings': row.aromatic_rings, 'best_affinity_kcal_mol': affinity, 'returncode': run.returncode})
    print('DOCKED', name, affinity, flush=True)
results_frame = pd.DataFrame(results)
results_frame.to_csv(DOCK / 'control_docking_scores.csv', index=False)
primary = results_frame[results_frame.matched_primary]
summary = {'riluzole': ril_props, 'n_primary_controls': len(primary), 'primary_median_best_affinity': float(primary.best_affinity_kcal_mol.median()), 'primary_min_best_affinity': float(primary.best_affinity_kcal_mol.min()), 'primary_max_best_affinity': float(primary.best_affinity_kcal_mol.max()), 'primary_scores': primary[['name', 'best_affinity_kcal_mol']].to_dict('records'), 'analog_scores': results_frame[~results_frame.matched_primary][['name', 'best_affinity_kcal_mol']].to_dict('records')}
(DOCK / 'control_docking_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
