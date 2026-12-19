from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial import cKDTree

root = Path(__file__).resolve().parents[2]
outdir = root / 'analysis/tables'
parser = PDBParser(QUIET=True)


def heavy_atoms(residue):
    return [atom for atom in residue.get_atoms() if atom.element != 'H']


structure = parser.get_structure('7QOX', root / 'data/raw/rcsb/7QOX.pdb')[0]
contact_rows = []
for antigen_chain, kng_chain in [('A', 'C'), ('B', 'D')]:
    antigen_residues = [r for r in structure[antigen_chain] if is_aa(r, standard=True)]
    kng_residues = [r for r in structure[kng_chain] if is_aa(r, standard=True)]
    kng_atoms = [(atom, residue) for residue in kng_residues for atom in heavy_atoms(residue)]
    tree = cKDTree(np.array([atom.coord for atom, residue in kng_atoms]))
    for antigen_residue in antigen_residues:
        distances = {}
        for antigen_atom in heavy_atoms(antigen_residue):
            for index in tree.query_ball_point(antigen_atom.coord, 4.5):
                kng_atom, kng_residue = kng_atoms[index]
                distance = float(np.linalg.norm(antigen_atom.coord - kng_atom.coord))
                key = kng_residue.id[1]
                distances[key] = min(distances.get(key, float('inf')), distance)
        for kng_number, distance in distances.items():
            if distance <= 4.5:
                contact_rows.append({
                    'klkb1_chain': antigen_chain,
                    'kng1_chain': kng_chain,
                    'klkb1_pdb_res': antigen_residue.id[1],
                    'klkb1_uniprot_res': antigen_residue.id[1] + 19,
                    'kng1_pdb_res': kng_number,
                    'kng1_uniprot_res': kng_number + 18,
                    'min_heavy_atom_distance': round(distance, 3),
                })
contacts = pd.DataFrame(contact_rows)
contacts.to_csv(outdir / '7qox_residue_contacts.tsv', sep='\t', index=False)
for (klkb1_chain, kng_chain), group in contacts.groupby(['klkb1_chain', 'kng1_chain']):
    print('7QOX', klkb1_chain, kng_chain,
          'KLKB1 residues', group.klkb1_pdb_res.nunique(),
          'range', group.klkb1_pdb_res.min(), group.klkb1_pdb_res.max(),
          'KNG1 residues', group.kng1_pdb_res.nunique(),
          'KNG1 range', group.kng1_pdb_res.min(), group.kng1_pdb_res.max())

checks = [
    ('4OGY_A_HL', '4OGY', 'A', 'H', 105, 'ARG', 'NH1', 483, 'OD2'),
    ('4OGY_A_HL', '4OGY', 'A', 'H', 106, 'ARG', 'NH1', 572, 'OD2'),
    ('4OGY_A_HL', '4OGY', 'A', 'H', 106, 'ARG', 'NH2', 572, 'OD1'),
    ('4OGY_A_HL', '4OGY', 'A', 'H', 31, 'HIS', 'NE2', 437, 'O'),
    ('4OGY_A_HL', '4OGY', 'A', 'L', 49, 'TYR', 'OH', 600, 'OE2'),
    ('4OGY_A_HL', '4OGY', 'A', 'L', 57, 'GLY', 'N', 527, 'OE1'),
    ('4OGY_A_HL', '4OGY', 'A', 'L', 50, 'LYS', 'NZ', 554, 'OD1'),
    ('4OGY_A_HL', '4OGY', 'A', 'L', 50, 'LYS', 'NZ', 554, 'OD2'),
    ('4OGY_B_MN', '4OGY', 'B', 'N', 50, 'LYS', 'NZ', 554, 'OD1'),
    ('4OGY_B_MN', '4OGY', 'B', 'N', 50, 'LYS', 'NZ', 554, 'OD2'),
]
polar_rows = []
for complex_name, pdb, antigen_chain, antibody_chain, antibody_res, antibody_aa, antibody_atom, antigen_res, antigen_atom in checks:
    model = parser.get_structure(pdb, root / f'data/raw/rcsb/{pdb}.pdb')[0]
    distance = model[antibody_chain][antibody_res][antibody_atom] - model[antigen_chain][antigen_res][antigen_atom]
    polar_rows.append({
        'complex': complex_name,
        'antibody_chain': antibody_chain,
        'antibody_res': antibody_res,
        'antibody_aa': antibody_aa,
        'antibody_atom': antibody_atom,
        'antigen_chain': antigen_chain,
        'antigen_uniprot_res': antigen_res,
        'antigen_atom': antigen_atom,
        'distance_A': round(float(distance), 3),
    })
polar = pd.DataFrame(polar_rows)
polar.to_csv(outdir / 'lanadelumab_key_polar_atoms.tsv', sep='\t', index=False)
print('\nKey atom distances:')
print(polar[['complex', 'antibody_chain', 'antibody_res', 'antibody_atom',
             'antigen_uniprot_res', 'antigen_atom', 'distance_A']].to_string(index=False))

nearest_rows = []
for pdb, antigen_chain, antibody_chains in [('4OGX', 'A', ['H', 'L']),
                                             ('4OGY', 'A', ['H', 'L']),
                                             ('4OGY', 'B', ['M', 'N'])]:
    model = parser.get_structure(pdb, root / f'data/raw/rcsb/{pdb}.pdb')[0]
    complex_name = f'{pdb}_{antigen_chain}_' + ''.join(antibody_chains)
    antibody_atoms = [(atom, residue, chain.id) for chain_id in antibody_chains
                      for chain in [model[chain_id]] for residue in chain
                      if is_aa(residue, standard=True) for atom in heavy_atoms(residue)]
    tree = cKDTree(np.array([atom.coord for atom, residue, chain in antibody_atoms]))
    for antigen_res in [434, 483, 572, 578, 599, 609]:
        residue = model[antigen_chain][antigen_res]
        best = None
        for antigen_atom in heavy_atoms(residue):
            distances, indices = tree.query(antigen_atom.coord, k=1)
            index = int(indices)
            antibody_atom, antibody_residue, antibody_chain = antibody_atoms[index]
            candidate = (float(distances), antigen_atom, antibody_atom, antibody_residue, antibody_chain)
            if best is None or candidate[0] < best[0]:
                best = candidate
        distance, antigen_atom, antibody_atom, antibody_residue, antibody_chain = best
        nearest_rows.append({
            'complex': complex_name,
            'antigen_uniprot_res': antigen_res,
            'antigen_nearest_atom': antigen_atom.name,
            'antibody_chain': antibody_chain,
            'antibody_res': antibody_residue.id[1],
            'antibody_aa': antibody_residue.resname,
            'antibody_nearest_atom': antibody_atom.name,
            'distance_A': round(distance, 3),
        })
nearest = pd.DataFrame(nearest_rows)
nearest.to_csv(outdir / 'catalytic_residue_nearest_atoms.tsv', sep='\t', index=False)
print('\nCatalytic/S1 nearest antibody atoms:')
print(nearest.pivot(index='antigen_uniprot_res', columns='complex', values='distance_A').to_string())
