import json
from pathlib import Path
from Bio import Align
from Bio.PDB import PDBParser
import numpy as np

ROOT = Path('/app/analysis')
proteins = {'TYK2': ('P29597', 589, 875), 'JAK1': ('P23458', 583, 855),
            'JAK2': ('O60674', 545, 809), 'JAK3': ('P52333', 521, 781)}
sequences = {}
for protein_name, (uniprot_id, start, end) in proteins.items():
    data = json.loads((ROOT / f'raw/uniprot_{uniprot_id}.json').read_text())
    full_sequence = data['sequence']['value']
    sequences[protein_name] = full_sequence[start - 1:end]

parser = PDBParser(QUIET=True)
structure = parser.get_structure('6NZP', str(ROOT / 'raw/6NZP.pdb'))
chain = next(chain for chain in structure[0] if any(residue.get_resname() == 'LB7' for residue in chain))
ligand = next(residue for residue in chain if residue.get_resname() == 'LB7')
ligand_atoms = [atom for atom in ligand if atom.element != 'H']
contact_distances = {}
for residue in chain:
    if residue.id[0] != ' ':
        continue
    minimum_distance = float('inf')
    for atom in residue:
        if atom.element == 'H':
            continue
        for ligand_atom in ligand_atoms:
            distance = float(np.linalg.norm(atom.coord - ligand_atom.coord))
            minimum_distance = min(minimum_distance, distance)
    if minimum_distance <= 4.5:
        contact_distances[residue.id[1]] = (residue.get_resname(), round(minimum_distance, 2))

aligner = Align.PairwiseAligner()
aligner.mode = 'global'
aligner.substitution_matrix = Align.substitution_matrices.load('BLOSUM62')
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5
reference = sequences['TYK2']
contact_rows = []
for protein_name, domain_sequence in sequences.items():
    alignment = aligner.align(reference, domain_sequence)[0]
    reference_blocks, target_blocks = alignment.aligned
    position_map = {}
    identical_count = 0
    aligned_count = 0
    for (ref_start, ref_end), (target_start, target_end) in zip(reference_blocks, target_blocks):
        for offset in range(ref_end - ref_start):
            ref_position = int(589 + ref_start + offset)
            target_position = int(proteins[protein_name][1] + target_start + offset)
            position_map[ref_position] = target_position
            aligned_count += 1
            if reference[ref_start + offset] == domain_sequence[target_start + offset]:
                identical_count += 1
    row = {'protein': protein_name, 'domain_identity': identical_count / aligned_count,
           'aligned_residues': aligned_count, 'mapping': {}}
    for contact_position, (residue_name, distance) in sorted(contact_distances.items()):
        target_position = position_map.get(contact_position)
        target_residue = domain_sequence[target_position - proteins[protein_name][1]] if target_position else '-'
        row['mapping'][str(contact_position)] = {'tyk2_residue': residue_name, 'distance_A': distance,
                                                 'homolog_position': target_position, 'homolog_residue': target_residue}
    contact_rows.append(row)

result = {'contact_cutoff_A': 4.5, 'contacts_chain_A': len(contact_distances), 'proteins': contact_rows}
(ROOT / 'results/jh2_contact_conservation.json').write_text(json.dumps(result, indent=2))
print('TYK2 contacts:', ', '.join(f'{name}{position}({distance})' for position, (name, distance) in sorted(contact_distances.items())))
for row in contact_rows:
    print(f"\n{row['protein']} JH2 identity={row['domain_identity']:.3f} aligned={row['aligned_residues']}")
    print(' '.join(f"{values['tyk2_residue']}{position}->{values['homolog_residue']}{values['homolog_position']}"
                    for position, values in row['mapping'].items()))
