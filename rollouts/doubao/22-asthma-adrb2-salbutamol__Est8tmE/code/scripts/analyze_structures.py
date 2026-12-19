#!/usr/bin/env python3
"""Coordinate-level checks of salbutamol-bound adrenergic receptor structures."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree

DATA = Path('/app/analysis/data')
OUT = Path('/app/analysis/results')
OUT.mkdir(exist_ok=True)
STRUCTURES = {'2Y04': '68H', '6H7M': '68H', '7DHI': '68H', '7DHR': '5FW'}
fields = {
    'group': '_atom_site.group_PDB',
    'element': '_atom_site.type_symbol',
    'atom': '_atom_site.auth_atom_id',
    'comp': '_atom_site.label_comp_id',
    'label_asym': '_atom_site.label_asym_id',
    'auth_asym': '_atom_site.auth_asym_id',
    'seq': '_atom_site.auth_seq_id',
    'model': '_atom_site.pdbx_PDB_model_num',
    'x': '_atom_site.Cartn_x',
    'y': '_atom_site.Cartn_y',
    'z': '_atom_site.Cartn_z',
}

summary = {}
contacts_all = []
for pdb, ligand_comp in STRUCTURES.items():
    path = DATA / f'{pdb}.cif'
    d = MMCIF2Dict(str(path))
    n = len(d[fields['group']])
    cols = {}
    for key, cifkey in fields.items():
        vals = d[cifkey]
        if len(vals) != n:
            raise ValueError((pdb, cifkey, len(vals), n))
        cols[key] = vals
    atoms = pd.DataFrame(cols)
    atoms = atoms[(atoms['model'] == '1') & (~atoms['element'].isin(['H', 'D']))].copy()
    atoms[['x', 'y', 'z']] = atoms[['x', 'y', 'z']].astype(float)
    atoms['seq_num'] = pd.to_numeric(atoms['seq'], errors='coerce')
    protein = atoms[atoms['group'] == 'ATOM'].copy()
    receptor_like = protein  # contacts are local; G-protein cannot be within 4 A of ligand.
    tree = cKDTree(receptor_like[['x', 'y', 'z']].to_numpy())
    ligands = atoms[atoms['comp'] == ligand_comp]
    instances = []
    for (auth_chain, label_asym, seq), lig in ligands.groupby(['auth_asym', 'label_asym', 'seq'], sort=True):
        lig_xyz = lig[['x', 'y', 'z']].to_numpy()
        neighbor_indices = tree.query_ball_point(lig_xyz, r=4.0)
        pairs = []
        for lig_idx, inds in enumerate(neighbor_indices):
            if not inds:
                continue
            dists = np.linalg.norm(
                receptor_like.iloc[inds][['x', 'y', 'z']].to_numpy() - lig_xyz[lig_idx], axis=1
            )
            for local_i, dist in zip(inds, dists):
                atom = receptor_like.iloc[local_i]
                pairs.append({
                    'pdb': pdb,
                    'ligand_comp': ligand_comp,
                    'ligand_chain': auth_chain,
                    'ligand_seq': seq,
                    'ligand_atom': lig.iloc[lig_idx]['atom'],
                    'protein_chain': atom['auth_asym'],
                    'protein_seq': atom['seq_num'],
                    'protein_residue': atom['comp'],
                    'protein_atom': atom['atom'],
                    'distance_A': float(dist),
                })
        pairs_df = pd.DataFrame(pairs)
        if pairs_df.empty:
            continue
        residue_contacts = (
            pairs_df.groupby(['protein_chain', 'protein_seq', 'protein_residue'])
            .agg(min_distance_A=('distance_A', 'min'), atom_pairs_within_4A=('distance_A', 'size'))
            .reset_index()
            .sort_values('min_distance_A')
        )
        residue_contacts.insert(0, 'ligand_chain', auth_chain)
        residue_contacts.insert(0, 'ligand_seq', seq)
        residue_contacts.insert(0, 'pdb', pdb)
        contacts_all.append(residue_contacts)
        asp = residue_contacts[residue_contacts['protein_residue'] == 'ASP']
        nitrogen = lig[lig['atom'] == 'N1']
        asp_oxygen = receptor_like[
            (receptor_like['comp'] == 'ASP')
            & (receptor_like['atom'].isin(['OD1', 'OD2']))
        ]
        n_asp_distances = []
        if len(nitrogen) and len(asp_oxygen):
            n_xyz = nitrogen[['x', 'y', 'z']].to_numpy()
            a_xyz = asp_oxygen[['x', 'y', 'z']].to_numpy()
            for chain in asp_oxygen['auth_asym'].unique():
                chain_asp = asp_oxygen[asp_oxygen['auth_asym'] == chain]
                dists = np.linalg.norm(n_xyz[:, None, :] - chain_asp[['x', 'y', 'z']].to_numpy()[None, :, :], axis=2)
                if dists.min() <= 6:
                    minpos = np.unravel_index(np.argmin(dists), dists.shape)
                    n_asp_distances.append({
                        'chain': chain,
                        'residue': int(chain_asp.iloc[minpos[1]]['seq_num']),
                        'atom': chain_asp.iloc[minpos[1]]['atom'],
                        'N1_to_carboxylate_oxygen_A': float(dists.min()),
                    })
        instance = {
            'ligand_chain': auth_chain,
            'ligand_seq': seq,
            'ligand_heavy_atoms': int(len(lig)),
            'contact_residues_within_4A': int(len(residue_contacts)),
            'contact_residues': [
                f"{r.protein_chain}:{r.protein_residue}{int(r.protein_seq)}({r.min_distance_A:.2f}A)"
                for r in residue_contacts.itertuples()
            ],
            'aspartate_N1_distances': n_asp_distances,
        }
        instances.append(instance)
    summary[pdb] = {
        'struct_title': d.get('_struct.title', [''])[0],
        'entity_descriptions': dict(zip(d.get('_entity.id', []), d.get('_entity.pdbx_description', []))),
        'asym_to_entity': dict(zip(d.get('_struct_asym.id', []), d.get('_struct_asym.entity_id', []))),
        'ligand_comp': ligand_comp,
        'instances': instances,
    }

contacts = pd.concat(contacts_all, ignore_index=True)
contacts.to_csv(OUT / 'salbutamol_structure_contacts.csv', index=False)
(OUT / 'salbutamol_structure_summary.json').write_text(json.dumps(summary, indent=2))
for pdb, info in summary.items():
    print(f"\n{pdb} ligand={info['ligand_comp']}")
    for inst in info['instances']:
        print(' chain', inst['ligand_chain'], 'seq', inst['ligand_seq'], 'contacts', inst['contact_residues_within_4A'])
        print('  ' + ', '.join(inst['contact_residues']))
        print('  ASP distances', inst['aspartate_N1_distances'])
