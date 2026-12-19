import json
import math
import re
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.vectors import calc_dihedral
from rdkit import Chem

warnings.filterwarnings('ignore')
ROOT = Path('/app')
RAW = ROOT / 'analysis/raw/rcsb'
OUT = ROOT / 'analysis/processed'

parser = PDBParser(QUIET=True)
structure = parser.get_structure('1IEP', RAW / '1iep.pdb')
model = next(structure.get_models())
contacts = []
polar = []
for chain_id, ligand_resid in [('A', 201), ('B', 202)]:
    chain = model[chain_id]
    ligand = next(r for r in chain if r.id[0] == 'H_STI' or (r.resname == 'STI' and r.id[1] == ligand_resid))
    protein = [r for r in chain if r.id[0] == ' ']
    for residue in protein:
        distances = []
        for ligand_atom in ligand:
            for protein_atom in residue:
                distance = float(np.linalg.norm(ligand_atom.coord - protein_atom.coord))
                distances.append((distance, ligand_atom, protein_atom))
        distance, ligand_atom, protein_atom = min(distances, key=lambda item: item[0])
        if distance <= 4.5:
            contacts.append({'chain': chain_id, 'residue': f'{residue.resname}{residue.id[1]}',
                             'residue_number': residue.id[1], 'minimum_distance_A': distance,
                             'ligand_atom': ligand_atom.name, 'protein_atom': protein_atom.name})
        for ligand_atom in ligand:
            if ligand_atom.element not in ('N', 'O'):
                continue
            for protein_atom in residue:
                if protein_atom.element not in ('N', 'O'):
                    continue
                distance = float(np.linalg.norm(ligand_atom.coord - protein_atom.coord))
                if distance <= 3.6:
                    polar.append({'chain': chain_id, 'ligand_atom': ligand_atom.name,
                                  'residue': f'{residue.resname}{residue.id[1]}',
                                  'protein_atom': protein_atom.name, 'distance_A': distance})
pd.DataFrame(contacts).to_csv(OUT / 'imatinib_contacts_1IEP.tsv', sep='\t', index=False)
pd.DataFrame(polar).to_csv(OUT / 'imatinib_polar_contacts_1IEP.tsv', sep='\t', index=False)


def torsions(pdb_id):
    structure = parser.get_structure(pdb_id, RAW / f'{pdb_id}.pdb')
    result = []
    for chain in next(structure.get_models()):
        residues = {r.id[1]: r for r in chain if r.id[0] == ' '}
        if not all(i in residues for i in [380, 381, 382, 383]):
            continue
        row = {'pdb': pdb_id, 'chain': chain.id}
        for i in [380, 381, 382, 383]:
            residue = residues[i]
            try:
                phi = calc_dihedral(residues[i - 1]['C'].get_vector(), residue['N'].get_vector(),
                                    residue['CA'].get_vector(), residue['C'].get_vector()) * 180 / math.pi
                psi = calc_dihedral(residue['N'].get_vector(), residue['CA'].get_vector(),
                                    residue['C'].get_vector(), residues[i + 1]['N'].get_vector()) * 180 / math.pi
            except Exception:
                phi, psi = float('nan'), float('nan')
            row[f'{residue.resname}{i}_phi'] = phi
            row[f'{residue.resname}{i}_psi'] = psi
        row['Asp381CG_Lys271NZ_A'] = float(np.linalg.norm(residues[381]['CG'].coord - residues[271]['NZ'].coord))
        row['Asp381CG_Glu286OE2_A'] = float(np.linalg.norm(residues[381]['CG'].coord - residues[286]['OE2'].coord))
        result.append(row)
    return result

conformations = []
for pdb_id in ['1iep', '1m52', '2gqg', '2f4j']:
    conformations.extend(torsions(pdb_id))

reference = parser.get_structure('2gqg', RAW / '2gqg.pdb')
ref_chain = next(next(reference.get_models()).get_chains())
mob_chain = model['A']
fixed_atoms, moving_atoms = [], []
for number in range(240, 371):
    if number in range(310, 321):
        continue
    try:
        fixed_atoms.append(ref_chain[number]['CA'])
        moving_atoms.append(mob_chain[number]['CA'])
    except KeyError:
        pass
superimposer = Superimposer()
superimposer.set_atoms(fixed_atoms, moving_atoms)
rotation, translation = superimposer.rotran
for residue_number, atom_name in [(381, 'CG'), (382, 'CZ'), (383, 'CA')]:
    moving = mob_chain[residue_number][atom_name]
    transformed = np.dot(moving.coord, rotation) + translation
    fixed = ref_chain[residue_number][atom_name]
    displacement = float(np.linalg.norm(transformed - fixed.coord))
    conformations.append({'comparison': '1IEP_A_vs_2GQG_A_core_CA_superposition',
                          'residue_atom': f'{residue_number}:{atom_name}',
                          'displacement_A': displacement})
    print('core-superposed displacement', residue_number, atom_name, round(displacement, 2))
print('superposition CA RMSD', superimposer.rms)
geometry = pd.DataFrame(conformations)
geometry.to_csv(OUT / 'abl_DFG_geometry.tsv', sep='\t', index=False)

summary = {}
for pdb_id in ['1iep', '2gqg']:
    rows = geometry.loc[(geometry['pdb'] == pdb_id) & geometry['comparison'].isna()]
    summary[pdb_id] = {
        'Asp381_phi': rows['ASP381_phi'].tolist(),
        'Gly383_phi': rows['GLY383_phi'].tolist(),
        'Phe382_psi': rows['PHE382_psi'].tolist(),
        'Asp381CG_Lys271NZ_A': rows['Asp381CG_Lys271NZ_A'].tolist(),
    }
summary['phosphoTyr393_atom_records'] = {}
for pdb_id in ['1iep', '2gqg']:
    phospho = parser.get_structure(pdb_id, RAW / f'{pdb_id}.pdb')
    summary['phosphoTyr393_atom_records'][pdb_id] = sum(
        1 for chain in next(phospho.get_models()) for residue in chain
        if residue.resname == 'PTR' and residue.id[1] == 393 for _ in residue)
header = (RAW / '1iep.pdb').read_text()
summary['resolution_A_from_1IEP_PDB'] = float(
    re.search(r'REMARK   2 RESOLUTION\.\s+([0-9.]+) ANGSTROMS', header).group(1))
(OUT / 'structure_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))

mol = Chem.MolFromMolFile(ROOT / 'analysis/raw/pubchem/imatinib_CID5291.sdf', removeHs=False)
pubchem_inchi = Chem.MolToInchi(mol)
ccd_text = (RAW / 'STI.cif').read_text()
ccd_inchi = ccd_text.split('InChI=1S/')[1].split('"')[0]
ccd_inchi = 'InChI=1S/' + ccd_inchi
identity = {'pubchem_inchi': pubchem_inchi, 'RCSB_STI_inchi': ccd_inchi,
            'identical': pubchem_inchi == ccd_inchi}
counts = defaultdict(int)
for residue in model['A']:
    if residue.resname == 'STI':
        for atom in residue:
            counts[atom.element] += 1
identity['1IEP_chain_A_STI_elements'] = dict(counts)
(OUT / 'imatinib_structure_identity.json').write_text(json.dumps(identity, indent=2))
print(json.dumps(identity, indent=2))
print('\nPolar contacts (both chains):')
print(pd.DataFrame(polar)[['chain', 'ligand_atom', 'residue', 'protein_atom', 'distance_A']].to_string(index=False, float_format=lambda x: f'{x:.2f}'))
print('\nDFG geometry:')
print(pd.DataFrame(conformations).to_string(index=False, float_format=lambda x: f'{x:.1f}'))
