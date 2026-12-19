import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign

ROOT = Path('/app')
DOCK = ROOT / 'analysis/results/docking'
crystal = Chem.MolFromMolFile(str(DOCK / '4P6E_2FC_crystal.sdf'), removeHs=True)
docked = list(Chem.SDMolSupplier(str(DOCK / '2FC_docked.sdf'), removeHs=True))
rmsds = []
for model, mol in enumerate(docked, start=1):
    rms = rdMolAlign.CalcRMS(mol, crystal)
    rmsds.append({'model': model, 'rmsd_receptor_coordinates_A': rms})
affinity = []
for line in (DOCK / '2FC_vina.log').read_text().splitlines():
    if line.startswith('   ') and len(line.split()) >= 4:
        parts = line.split()
        if parts[0].isdigit():
            affinity.append(float(parts[1]))
for i, row in enumerate(rmsds):
    row['vina_affinity'] = affinity[i] if i < len(affinity) else None
(DOCK / '2FC_redocking_rmsd.json').write_text(json.dumps(rmsds, indent=2))
print('2FC first five', rmsds[:5])
print('2FC minimum RMSD', min(x['rmsd_receptor_coordinates_A'] for x in rmsds))
print('2FC best-score model RMSD', rmsds[0]['rmsd_receptor_coordinates_A'])

receptor_lines = (DOCK / '4P6E_receptor_A_allalt.pdb').read_text().splitlines()
residue_coords = {}
for line in receptor_lines:
    if not line.startswith('ATOM') or line[16] not in ' A':
        continue
    key = (line[17:20].strip(), int(line[22:26]), line[21])
    atom = line[12:16].strip()
    xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    residue_coords.setdefault(key, {})[atom] = xyz

for ligand_name, filename in [('2FC', '2FC_docked.sdf'), ('riluzole', 'riluzole_4P6E_docked.sdf')]:
    mols = list(Chem.SDMolSupplier(str(DOCK / filename), removeHs=True))
    mol = mols[0]
    conf = mol.GetConformer()
    ligand_xyz = conf.GetPositions()
    contacts = []
    for (resname, resnum, chain), atoms in residue_coords.items():
        if resnum > 218:
            continue
        for atom, xyz in atoms.items():
            distance = np.linalg.norm(ligand_xyz - xyz, axis=1).min()
            if distance <= 4.0:
                contacts.append({'residue': f'{resname}{resnum}', 'atom': atom, 'min_distance_A': float(distance)})
    close_residues = sorted(set(x['residue'] for x in contacts), key=lambda r: int(''.join(c for c in r if c.isdigit())))
    catalytic_distances = {}
    for res in ['CYS25', 'HIS164', 'ASN184']:
        key = (res[:3], int(res[3:]), 'A')
        if key in residue_coords:
            catalytic_distances[res] = {atom: float(np.linalg.norm(ligand_xyz - xyz, axis=1).min()) for atom, xyz in residue_coords[key].items()}
    result = {'ligand': ligand_name, 'model': 1, 'vina_affinity': affinity[0] if ligand_name == '2FC' else -6.05, 'close_residues_within_4A': close_residues, 'catalytic_atom_distances_A': catalytic_distances, 'contacts': contacts}
    (DOCK / f'{ligand_name}_best_pose_contacts.json').write_text(json.dumps(result, indent=2))
    print('\n', ligand_name, 'close residues', close_residues)
    for res, atoms in catalytic_distances.items():
        print(res, {a: round(d, 2) for a, d in atoms.items() if a in ['SG', 'ND1', 'NE2', 'OD1', 'ND2', 'CA']})
