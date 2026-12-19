#!/usr/bin/env python3
"""Audit tafamidis identity and contacts in RCSB biological assemblies."""
import gzip
import json
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd
from Bio import Align
from rdkit import Chem
from scipy.spatial import cKDTree

ROOT = Path('/app/analysis')
RAW = ROOT / 'raw'
OUT = ROOT / 'processed'
STRUCT = RAW / 'structures'
PDB_IDS = ['3TCT', '4HIS', '6E6Z', '6E72', '6E74', '6E77', '6FFT', '8YQD', '9S94', '9S95']
APO_IDS = ['1TTA']
CONTACT_CUTOFF = 4.0

uniprot = json.loads((RAW / 'uniprot_P02766.json').read_text())
reference_full = uniprot['sequence']['value']
reference_mature = reference_full[20:]

aligner = Align.PairwiseAligner()
aligner.mode = 'local'
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5


def entity_mismatches(pdb):
    path = RAW / (f'rcsb_{pdb}_polymer1.json' if pdb != '1TTA' else 'rcsb_1TTA_polymer1.json')
    data = json.loads(path.read_text())
    seq = data.get('entity_poly', {}).get('pdbx_seq_one_letter_code_can', '').replace('\n', '')
    alignment = aligner.align(reference_full, seq)[0]
    mismatches = []
    for (ref_start, ref_end), (query_start, query_end) in zip(*alignment.aligned):
        for offset in range(ref_end - ref_start):
            ref_index = ref_start + offset
            query_index = query_start + offset
            if reference_full[ref_index] != seq[query_index]:
                mismatches.append({
                    'precursor_position': int(ref_index + 1),
                    'mature_position': int(ref_index + 1 - 20),
                    'reference': reference_full[ref_index],
                    'observed': seq[query_index],
                })
    return seq, mismatches


def chain_position_map(residues):
    sequence = ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in residues)
    alignment = aligner.align(reference_mature, sequence)[0]
    mapping = {}
    for (ref_start, ref_end), (query_start, query_end) in zip(*alignment.aligned):
        for offset in range(ref_end - ref_start):
            mapping[query_start + offset] = int(ref_start + offset + 1)
    return mapping


def load_assembly(pdb):
    path = STRUCT / f'{pdb}-assembly1.cif.gz'
    block = gemmi.cif.read(str(path)).sole_block()
    return gemmi.make_structure_from_block(block)


def analyze_structure(pdb):
    structure = load_assembly(pdb)
    protein_chains = []
    ligand_residues = []
    for chain_index, chain in enumerate(structure[0]):
        amino_residues = [r for r in chain if r.het_flag == 'A']
        if amino_residues:
            mapping = chain_position_map(amino_residues)
            records = []
            for residue_index, residue in enumerate(amino_residues):
                atoms = [a for a in residue if a.element.name not in ('H', 'D')]
                if not atoms or residue_index not in mapping:
                    continue
                coordinates = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms], dtype=float)
                records.append({
                    'chain': chain.name,
                    'chain_uid': f'{chain.name}#{chain_index}',
                    'residue_name': residue.name,
                    'auth_seq': int(residue.seqid.num),
                    'mature_position': mapping[residue_index],
                    'coordinates': coordinates,
                })
            protein_chains.extend(records)
        for residue in chain:
            if residue.name == '3MI':
                atoms = [a for a in residue if a.element.name not in ('H', 'D')]
                coordinates = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms], dtype=float)
                occupancies = [float(a.occ) for a in atoms]
                ligand_residues.append({
                    'chain': chain.name,
                    'auth_seq': int(residue.seqid.num),
                    'coordinates': coordinates,
                    'n_atoms': len(atoms),
                    'occupancy_min': min(occupancies) if occupancies else None,
                    'occupancy_max': max(occupancies) if occupancies else None,
                })

    all_atom_coordinates = np.vstack([r['coordinates'] for r in protein_chains])
    atom_to_residue = np.concatenate([
        np.full(len(r['coordinates']), residue_index, dtype=int)
        for residue_index, r in enumerate(protein_chains)
    ])
    tree = cKDTree(all_atom_coordinates)

    ligand_rows = []
    for ligand_index, ligand in enumerate(ligand_residues):
        distances, indices = tree.query(ligand['coordinates'], k=1)
        nearby_residue_indices = np.unique(atom_to_residue[indices[distances <= CONTACT_CUTOFF]])
        contacts = {}
        contact_chains = set()
        for residue_index in nearby_residue_indices:
            residue = protein_chains[int(residue_index)]
            delta = ligand['coordinates'][:, None, :] - residue['coordinates'][None, :, :]
            min_distance = float(np.sqrt((delta ** 2).sum(axis=2)).min())
            if min_distance > CONTACT_CUTOFF:
                continue
            pos = residue['mature_position']
            contact_chains.add(residue['chain_uid'])
            if pos not in contacts or min_distance < contacts[pos]['min_distance_A']:
                contacts[pos] = {
                    'mature_position': pos,
                    'residue_name': residue['residue_name'],
                    'auth_seq': residue['auth_seq'],
                    'min_distance_A': min_distance,
                }
        ligand_rows.append({
            'pdb_id': pdb,
            'ligand_index': ligand_index + 1,
            'ligand_chain': ligand['chain'],
            'ligand_auth_seq': ligand['auth_seq'],
            'n_ligand_atoms': ligand['n_atoms'],
            'occupancy_min': ligand['occupancy_min'],
            'occupancy_max': ligand['occupancy_max'],
            'n_contact_residues': len(contacts),
            'n_contact_chains': len(contact_chains),
            'bridges_protein_chains': len(contact_chains) >= 2,
            'contact_positions': sorted(contacts),
            'contacts': list(contacts.values()),
        })

    _, mismatches = entity_mismatches(pdb)
    return {
        'pdb_id': pdb,
        'n_protein_chains': len({r['chain_uid'] for r in protein_chains}),
        'n_residues_mapped': len(protein_chains),
        'n_3mi_ligand_models': len(ligand_residues),
        'sequence_mismatches_vs_precursor': mismatches,
        'ligands': ligand_rows,
    }


results = [analyze_structure(pdb) for pdb in PDB_IDS]
apo_results = [analyze_structure(pdb) for pdb in APO_IDS]

contact_rows = []
for result in results:
    for ligand in result['ligands']:
        for contact in ligand['contacts']:
            contact_rows.append({
                'pdb_id': result['pdb_id'],
                'ligand_index': ligand['ligand_index'],
                **contact,
            })
contacts_df = pd.DataFrame(contact_rows)
contacts_df.to_csv(OUT / 'tafamidis_contacts.tsv', sep='\t', index=False)

frequency = contacts_df.groupby('mature_position').agg(
    residue_name=('residue_name', 'first'),
    n_entries=('pdb_id', 'nunique'),
    n_ligand_models=('ligand_index', 'count'),
    median_min_distance_A=('min_distance_A', 'median'),
).reset_index().sort_values(['n_entries', 'mature_position'], ascending=[False, True])
frequency['fraction_of_10_entries'] = frequency.n_entries / len(PDB_IDS)
frequency.to_csv(OUT / 'tafamidis_contact_frequency.tsv', sep='\t', index=False)

variant_rows = []
for result in results + apo_results:
    mismatches = result['sequence_mismatches_vs_precursor']
    variant_rows.append({
        'pdb_id': result['pdb_id'],
        'n_protein_chains': result['n_protein_chains'],
        'n_ligands': result['n_3mi_ligand_models'],
        'variant': ';'.join(
            f"{m['reference']}{m['mature_position']}{m['observed']}" for m in mismatches
        ) or 'WT',
    })
pd.DataFrame(variant_rows).to_csv(OUT / 'tafamidis_structure_variants.tsv', sep='\t', index=False)

# Identity cross-check between PubChem SDF and the RCSB chemical component dictionary.
pubchem_mol = Chem.MolFromMolFile(str(RAW / 'pubchem_11001318.sdf'))
pubchem_key = Chem.MolToInchiKey(pubchem_mol)
chemcomp = json.loads((RAW / 'rcsb_chemcomp_3MI.json').read_text())
ccd_keys = [
    d['descriptor'] for d in chemcomp.get('pdbx_chem_comp_descriptor', [])
    if d.get('type') == 'InChIKey'
]

summary = {
    'pubchem_cid': 11001318,
    'pubchem_sdf_inchikey': pubchem_key,
    'rcsb_3mi_inchikey': ccd_keys,
    'identity_match': pubchem_key in ccd_keys,
    'contact_cutoff_A': CONTACT_CUTOFF,
    'n_holo_entries': len(PDB_IDS),
    'entries': [{k: v for k, v in r.items() if k != 'ligands'} for r in results],
    'apo_entries': [{k: v for k, v in r.items() if k != 'ligands'} for r in apo_results],
    'n_ligand_models_total': sum(r['n_3mi_ligand_models'] for r in results),
    'ligand_models_bridging_two_or_more_chains': sum(
        ligand['bridges_protein_chains'] for r in results for ligand in r['ligands']
    ),
    'median_contact_residues_per_ligand_model': float(np.median([
        ligand['n_contact_residues'] for r in results for ligand in r['ligands']
    ])),
    'consensus_contacts_present_in_at_least_8_entries': frequency.loc[
        frequency.n_entries >= 8
    ].to_dict('records'),
    'all_contact_positions': frequency.to_dict('records'),
    'limitations': [
        'Static crystal/cryo-EM coordinates establish binding poses and assembly state, not binding affinity or dissociation kinetics.',
        'Alternate ligand conformations and symmetry copies are retained as separate ligand models; residue frequencies are collapsed by mature TTR position.',
        'Crystallization can select the tetrameric state, so tetramer presence in holo structures is not by itself proof of kinetic stabilization.',
    ],
}
(OUT / 'tafamidis_structural_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
