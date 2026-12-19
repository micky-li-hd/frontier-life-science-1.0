import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path('/app')
RAW = ROOT / 'data/raw/rcsb6f7b'
TABLES = ROOT / 'analysis/tables'
RESULTS = ROOT / 'analysis/results'

parser = PDBParser(QUIET=True)
structure = parser.get_structure('6f7b', str(RAW / '6f7b.pdb'))
model = structure[0]
protein_atoms = [atom for atom in model.get_atoms() if atom.get_parent().id[0] == ' ']
ligand_atoms = [atom for atom in model.get_atoms() if atom.get_parent().resname == 'CVQ']
from Bio.PDB.NeighborSearch import NeighborSearch
neighbor_search = NeighborSearch(protein_atoms)
contact_rows = []
for ligand_atom in ligand_atoms:
    for protein_atom in neighbor_search.search(ligand_atom.coord, 5.0, 'A'):
        residue = protein_atom.get_parent()
        distance = float(np.linalg.norm(ligand_atom.coord - protein_atom.coord))
        contact_rows.append({
            'resname': residue.resname,
            'resseq': residue.id[1],
            'atom': protein_atom.name,
            'ligand': ligand_atom.get_parent().resname,
            'ligatom': ligand_atom.name,
            'distance_A': distance,
        })
contacts = pd.DataFrame(contact_rows)
contacts.to_csv(TABLES / '6f7b_CVQ_protein_atom_contacts_5A.csv', index=False)
minimum_distances = contacts.groupby(['resname', 'resseq']).distance_A.min()
polar_atom_names = ['N', 'O', 'OG', 'OD1', 'OD2', 'OE1', 'OE2', 'NZ', 'NH1', 'NH2']
polar_contacts = contacts[
    contacts.atom.isin(polar_atom_names)
    & contacts.ligatom.str.startswith(('N', 'O'))
    & (contacts.distance_A <= 3.5)
].sort_values('distance_A')

entry = json.loads((RAW / 'entry.json').read_text())
uniprot = json.loads((ROOT / 'data/raw/uniprot_O43683.json').read_text())
component = json.loads((RAW / 'nonpolymer2.json').read_text())
cif = MMCIF2Dict(str(RAW / '6f7b.cif'))
ligand_residue = next(residue for residue in model['A'] if residue.resname == 'CVQ')
summary = {
    'pdb_id': '6F7B',
    'title': entry['struct']['title'],
    'experimental_method': entry['exptl'][0]['method'],
    'resolution_A': entry['rcsb_entry_info']['resolution_combined'][0],
    'R_work': entry['refine'][0]['ls_R_factor_R_work'],
    'R_free': entry['refine'][0]['ls_R_factor_R_free'],
    'free_reflection_fraction': entry['refine'][0]['ls_percent_reflns_R_free'],
    'ramachandran_outlier_percent': entry['pdbx_vrpt_summary_geometry'][0]['percent_ramachandran_outliers'],
    'clashscore': entry['pdbx_vrpt_summary_geometry'][0]['clashscore'],
    'uniprot': 'O43683',
    'uniprot_length': uniprot['sequence']['length'],
    'construct_alignment': {
        'db_start': cif['_struct_ref_seq.db_align_beg'][0],
        'db_end': cif['_struct_ref_seq.db_align_end'][0],
    },
    'kinase_features': [
        {
            'type': feature['type'],
            'start': feature['location']['start'].get('value'),
            'end': feature['location']['end'].get('value'),
            'ligand': feature.get('ligand', {}).get('name'),
            'description': feature.get('description', ''),
        }
        for feature in uniprot['features']
        if feature['type'] in ['Domain', 'Binding site', 'Active site']
        and feature['location']['start'].get('value', 0) >= 700
    ],
    'ligand': {
        'component': 'CVQ',
        'name': component['pdbx_entity_nonpoly']['name'],
        'formula': 'C27H24F2N6O4',
        'mean_B_A2': float(np.mean([atom.bfactor for atom in ligand_residue])),
        'occupancies': sorted(set(atom.occupancy for atom in ligand_residue)),
    },
    'residues_within_4A': [
        {'resname': residue_name, 'resseq': int(residue_number), 'minimum_distance_A': float(distance)}
        for (residue_name, residue_number), distance in minimum_distances[minimum_distances <= 4.0].sort_values().items()
    ],
    'polar_contacts_within_3p5A': polar_contacts[['resname', 'resseq', 'atom', 'ligatom', 'distance_A']].to_dict(orient='records'),
    'interpretation': 'Experimental co-crystal shows direct ligand occupancy in the kinase ATP-pocket region; coordinates alone do not measure enzymatic inhibition, IC50, Ki, or ATP competition.',
}
(RESULTS / 'structural_summary.json').write_text(json.dumps(summary, indent=2))

reference = parser.get_structure('5dmz', str(RAW / '5DMZ.pdb'))[0]
target_residues = {residue.id[1]: residue for residue in model['A'] if residue.id[0] == ' ' and 'CA' in residue}
best_chain = None
best_common = []
best_reference_residues = {}
for chain in reference:
    reference_residues = {residue.id[1]: residue for residue in chain if residue.id[0] == ' ' and 'CA' in residue}
    common = sorted(set(target_residues) & set(reference_residues))
    if len(common) > len(best_common):
        best_chain = chain
        best_common = common
        best_reference_residues = reference_residues
fixed_atoms = [target_residues[number]['CA'] for number in best_common]
moving_atoms = [best_reference_residues[number]['CA'] for number in best_common]
superimposer = Superimposer()
superimposer.set_atoms(fixed_atoms, moving_atoms)
rotation, translation = superimposer.rotran
comparison_rows = []
for residue in best_chain:
    if residue.resname != 'ADP':
        continue
    for adp_atom in residue:
        transformed_coordinates = adp_atom.coord @ rotation + translation
        distances = [float(np.linalg.norm(transformed_coordinates - cvq_atom.coord)) for cvq_atom in ligand_atoms]
        nearest_index = int(np.argmin(distances))
        comparison_rows.append({
            'adp_atom': adp_atom.name,
            'cvq_atom': ligand_atoms[nearest_index].name,
            'minimum_distance_A': min(distances),
        })
comparison = {
    'reference': '5DMZ',
    'chain': best_chain.id,
    'common_ca': len(best_common),
    'ca_rmsd_A': float(superimposer.rms),
    'adp_cvq_atom_distances': comparison_rows,
    'minimum_adp_cvq_distance_A': min(row['minimum_distance_A'] for row in comparison_rows),
    'median_adp_cvq_atom_distance_A': float(np.median([row['minimum_distance_A'] for row in comparison_rows])),
    'interpretation': 'Ligand volumes overlap after kinase-domain superposition; this supports ATP-pocket occupancy but is not a measured competition assay.',
}
(RESULTS / 'adp_cvq_structural_comparison.json').write_text(json.dumps(comparison, indent=2))
print(json.dumps({
    'resolution_A': summary['resolution_A'],
    'construct': summary['construct_alignment'],
    'residues_within_4A': len(summary['residues_within_4A']),
    'polar_contacts': len(summary['polar_contacts_within_3p5A']),
    'adp_ca_rmsd_A': comparison['ca_rmsd_A'],
    'minimum_adp_cvq_distance_A': comparison['minimum_adp_cvq_distance_A'],
}, indent=2))
