import json
from pathlib import Path

import numpy as np
import requests
from Bio import Align
from Bio.PDB import PDBParser, Superimposer

ROOT = Path('/app/analysis')
STRUCTURES = ROOT / 'raw/structures'
STRUCTURES.mkdir(exist_ok=True)
proteins = {
    'TYK2': {'uniprot': 'P29597', 'domain_start': 589, 'domain_end': 875, 'pdb': '6NZP', 'source': 'X-ray'},
    'JAK1': {'uniprot': 'P23458', 'domain_start': 583, 'domain_end': 855, 'pdb': '4L00', 'source': 'X-ray, apo JH2'},
    'JAK2_apo': {'uniprot': 'O60674', 'domain_start': 545, 'domain_end': 809, 'pdb': '4FVP', 'source': 'X-ray, apo JH2'},
    'JAK2_ligand': {'uniprot': 'O60674', 'domain_start': 545, 'domain_end': 809, 'pdb': '5USZ', 'source': 'X-ray, JH2 with JNJ-7706621'},
    'JAK3_AF': {'uniprot': 'P52333', 'domain_start': 521, 'domain_end': 781, 'pdb': 'AF-P52333-F1-model_v6',
                'url': 'https://alphafold.ebi.ac.uk/files/AF-P52333-F1-model_v6.pdb', 'source': 'AlphaFold predicted full-length; no experimental JH2 structure found in UniProt PDB cross-references'}
}
for protein_name, info in proteins.items():
    path = STRUCTURES / f'{info["pdb"]}.pdb'
    if not path.exists():
        response = requests.get(info.get('url', f'https://files.rcsb.org/download/{info["pdb"]}.pdb'), timeout=120)
        response.raise_for_status()
        path.write_bytes(response.content)
    info['path'] = path
    sequence_data = json.loads((ROOT / f'raw/uniprot_{info["uniprot"]}.json').read_text())
    full_sequence = sequence_data['sequence']['value']
    info['domain_sequence'] = full_sequence[info['domain_start'] - 1:info['domain_end']]

aligner = Align.PairwiseAligner()
aligner.mode = 'global'
aligner.substitution_matrix = Align.substitution_matrices.load('BLOSUM62')
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5
reference_info = proteins['TYK2']
reference_alignment = aligner.align(reference_info['domain_sequence'], reference_info['domain_sequence'])[0]

parser = PDBParser(QUIET=True)
reference_structure = parser.get_structure('6NZP', str(reference_info['path']))
reference_chain = next(chain for chain in reference_structure[0] if any(residue.get_resname() == 'LB7' for residue in chain))
reference_residues = {residue.id[1]: residue for residue in reference_chain if residue.id[0] == ' '}
ligand = next(residue for residue in reference_chain if residue.get_resname() == 'LB7')
ligand_atoms = [atom for atom in ligand if atom.element != 'H']
contact_positions = []
for position, residue in reference_residues.items():
    minimum_distance = min(float(np.linalg.norm(atom.coord - ligand_atom.coord))
                           for atom in residue if atom.element != 'H' for ligand_atom in ligand_atoms)
    if minimum_distance <= 4.5:
        contact_positions.append(position)

def ca_atom(residue):
    return residue['CA'] if residue is not None and 'CA' in residue else None

def position_map(homolog_info):
    alignment = aligner.align(reference_info['domain_sequence'], homolog_info['domain_sequence'])[0]
    reference_blocks, target_blocks = alignment.aligned
    mapping = {}
    for (ref_start, ref_end), (target_start, target_end) in zip(reference_blocks, target_blocks):
        for offset in range(ref_end - ref_start):
            reference_position = int(reference_info['domain_start'] + ref_start + offset)
            target_position = int(homolog_info['domain_start'] + target_start + offset)
            mapping[reference_position] = target_position
    return mapping

def count_clashes(protein_chain, distance_cutoff):
    protein_atoms = [atom for residue in protein_chain if residue.id[0] == ' '
                     for atom in residue if atom.element != 'H']
    coordinates = np.array([atom.coord for atom in protein_atoms])
    ligand_coordinates = np.array([atom.coord for atom in ligand_atoms])
    clashes = 0
    closest = float('inf')
    for ligand_coordinate in ligand_coordinates:
        distances = np.linalg.norm(coordinates - ligand_coordinate, axis=1)
        closest = min(closest, float(distances.min()))
        clashes += int((distances < distance_cutoff).sum())
    return clashes, closest

results = []
for protein_name, info in proteins.items():
    structure = parser.get_structure(info['pdb'], str(info['path']))
    chain = next(iter(structure[0]))
    residues = {residue.id[1]: residue for residue in chain if residue.id[0] == ' '}
    mapping = position_map(info)
    common_positions = [position for position in reference_residues
                        if position in mapping and mapping[position] in residues
                        and ca_atom(reference_residues[position]) is not None and ca_atom(residues[mapping[position]]) is not None]
    fixed_atoms = [ca_atom(reference_residues[position]) for position in common_positions]
    moving_atoms = [ca_atom(residues[mapping[position]]) for position in common_positions]
    superposer = Superimposer()
    superposer.set_atoms(fixed_atoms, moving_atoms)
    superposer.apply([atom for residue in chain for atom in residue])
    global_rmsd = superposer.rms

    pocket_positions = [position for position in contact_positions
                        if position in mapping and mapping[position] in residues]
    pocket_fixed = [ca_atom(reference_residues[position]) for position in pocket_positions]
    pocket_moving = [ca_atom(residues[mapping[position]]) for position in pocket_positions]
    pocket_structure = parser.get_structure(info['pdb'] + '_pocket', str(info['path']))
    pocket_chain = next(iter(pocket_structure[0]))
    pocket_residues = {residue.id[1]: residue for residue in pocket_chain if residue.id[0] == ' '}
    pocket_moving = [ca_atom(pocket_residues[mapping[position]]) for position in pocket_positions]
    pocket_superposer = Superimposer()
    pocket_superposer.set_atoms(pocket_fixed, pocket_moving)
    pocket_superposer.apply([atom for residue in pocket_chain for atom in residue])
    clash_counts = {str(cutoff): count_clashes(pocket_chain, cutoff)[0] for cutoff in [2.0, 2.5, 3.0]}
    closest_distance = count_clashes(pocket_chain, 10.0)[1]
    identical_contacts = 0
    for position in contact_positions:
        target_position = mapping.get(position)
        if target_position is None:
            continue
        reference_residue_name = reference_residues[position].get_resname()
        target_residue_name = residues[target_position].get_resname()
        if reference_residue_name == target_residue_name:
            identical_contacts += 1
    result = {'protein': protein_name, 'pdb': info['pdb'], 'source': info['source'], 'common_ca': len(common_positions),
              'global_ca_rmsd_A': global_rmsd, 'pocket_ca': len(pocket_positions),
              'pocket_ca_rmsd_A': pocket_superposer.rms,
              'identical_contact_residues': identical_contacts, 'contact_residues': len(contact_positions),
              'clash_atom_counts_after_pocket_alignment': clash_counts,
              'closest_protein_ligand_atom_distance_A': closest_distance}
    results.append(result)
    print(json.dumps(result))

(ROOT / 'results/jak_structural_comparison.json').write_text(json.dumps(results, indent=2))
