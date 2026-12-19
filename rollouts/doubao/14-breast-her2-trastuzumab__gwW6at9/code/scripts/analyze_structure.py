#!/usr/bin/env python3
import copy
import json
from collections import defaultdict
from pathlib import Path

import requests
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

OUT = Path('/app/analysis/results')
PDB = Path('/app/data/pdb/1N8Z.pdb')


def heavy_atoms(chain):
    return [a for r in chain if r.id[0] == ' ' for a in r.get_atoms() if a.element != 'H']


def residue_label(residue):
    return f"{residue.get_resname()}{residue.id[1]}{residue.id[2].strip()}"


def main():
    entry = requests.get('https://data.rcsb.org/rest/v1/core/entry/1N8Z', timeout=45).json()
    entities = {i: requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/1N8Z/{i}', timeout=45).json() for i in [1, 2, 3]}
    entity3 = entities[3]
    uniprot = requests.get('https://rest.uniprot.org/uniprotkb/P04626.json', timeout=45).json()
    (OUT / 'uniprot_P04626.json').write_text(json.dumps(uniprot))

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('1N8Z', str(PDB))
    model = structure[0]
    chains = {c.id: c for c in model}
    assert set(chains) >= {'A', 'B', 'C'}

    antigen_atoms = heavy_atoms(chains['C'])
    contacts = []
    per_chain = {}
    for antibody_chain in ['A', 'B']:
        pairs = []
        antibody_residues = []
        for ar in chains[antibody_chain]:
            if ar.id[0] != ' ':
                continue
            ar_atoms = [a for a in ar.get_atoms() if a.element != 'H']
            if not ar_atoms:
                continue
            near = set()
            for aa in ar_atoms:
                for ag in antigen_atoms:
                    d = aa - ag
                    if d <= 4.5:
                        near.add(ag.get_parent())
                        pairs.append({
                            'antibody_chain': antibody_chain,
                            'antibody_residue': residue_label(ar),
                            'antigen_residue': residue_label(ag.get_parent()),
                            'distance_A': round(float(d), 3),
                        })
            if near:
                antibody_residues.append(residue_label(ar))
        antigen_residues = sorted({p['antigen_residue'] for p in pairs})
        per_chain[antibody_chain] = {
            'antibody_contact_residues': antibody_residues,
            'antigen_contact_residues': antigen_residues,
            'atom_pair_records_under_4.5A': len(pairs),
            'minimum_atom_distance_A': min((p['distance_A'] for p in pairs), default=None),
        }
        contacts.extend(pairs)

    # SASA in the intact complex, then in isolated chains copied from it.
    sr = ShrakeRupley(probe_radius=1.4, n_points=200)
    sr.compute(model, level='A')
    complex_sasa = {c.id: sum(a.sasa for a in heavy_atoms(c)) for c in model}
    # Compare the intact complex with A+B and C alone, preserving the antibody
    # light/heavy interface so that only antigen burial is counted.
    ab_model = copy.deepcopy(model)
    ab_model.detach_child('C')
    sr.compute(ab_model, level='A')
    ab_sasa = {cid: sum(a.sasa for a in heavy_atoms(ab_model[cid])) for cid in ['A', 'B']}
    c_model = copy.deepcopy(model)
    c_model.detach_child('A')
    c_model.detach_child('B')
    sr.compute(c_model, level='A')
    c_sasa = sum(a.sasa for a in heavy_atoms(c_model['C']))
    buried = {
        'A': ab_sasa['A'] - complex_sasa['A'],
        'B': ab_sasa['B'] - complex_sasa['B'],
        'C': c_sasa - complex_sasa['C'],
    }

    # Map observed PDB antigen residues to UniProt P04626 positions by global alignment.
    pdb_residues = [r for r in chains['C'] if r.id[0] == ' ']
    pdb_seq = ''.join({'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}.get(r.get_resname(), 'X') for r in pdb_residues)
    up_seq = uniprot['sequence']['value']
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(up_seq, pdb_seq)[0]
    up_to_pdb = {}
    pdb_to_up = {}
    for (u0, u1), (p0, p1) in zip(alignment.aligned[0], alignment.aligned[1]):
        for u, p in zip(range(u0, u1), range(p0, p1)):
            up_to_pdb[u + 1] = p + 1
            pdb_to_up[p + 1] = u + 1
    pdb_index_to_auth = {i + 1: r.id[1] for i, r in enumerate(pdb_residues)}
    antigen_contact_auth = set()
    for cid in ['A', 'B']:
        for label in per_chain[cid]['antigen_contact_residues']:
            import re
            num = int(re.search(r'(-?\d+)', label).group(1))
            antigen_contact_auth.add(num)
    auth_to_up = {}
    for idx, auth in pdb_index_to_auth.items():
        if idx in pdb_to_up:
            auth_to_up[auth] = pdb_to_up[idx]
    contact_up = sorted({auth_to_up[a] for a in antigen_contact_auth if a in auth_to_up})

    features = []
    for feat in uniprot.get('features', []):
        if feat['type'] in ('Domain', 'Region', 'Topological domain', 'Signal', 'Transmembrane'):
            start = feat['location']['start']['value']
            end = feat['location']['end']['value']
            overlap = len(set(range(start, end + 1)).intersection(contact_up))
            if overlap:
                features.append({'type': feat['type'], 'description': feat.get('description', ''),
                                 'start': start, 'end': end, 'contact_residue_overlap': overlap})

    result = {
        'pdb': '1N8Z',
        'resolution_A': entry.get('rcsb_entry_info', {}).get('resolution_combined'),
        'entity_descriptions': {
            cid: entities[i].get('rcsb_polymer_entity', {}).get('pdbx_description')
            for i, cid in [(1, 'A'), (2, 'B'), (3, 'C')]
        },
        'entity_sequences': {
            cid: entities[i].get('entity_poly', {}).get('pdbx_seq_one_letter_code_can')
            for i, cid in [(1, 'A'), (2, 'B'), (3, 'C')]
        },
        'chain_lengths': {c.id: len([r for r in c if r.id[0] == ' ']) for c in [chains['A'], chains['B'], chains['C']]},
        'contacts_4.5A': per_chain,
        'unique_antigen_contact_residues': sorted(antigen_contact_auth),
        'buried_sasa_A2': {
            'light_chain_A': buried['A'], 'heavy_chain_B': buried['B'],
            'antigen_C': buried['C'], 'total_antibody_A+B': buried['A'] + buried['B'],
        },
        'uniprot_contact_positions': contact_up,
        'uniprot_features_overlapping_contacts': features,
        'alignment_score': alignment.score,
    }
    (OUT / 'structure_1n8z.json').write_text(json.dumps(result, indent=2))
    (OUT / 'structure_contacts.tsv').write_text(
        'antibody_chain\tantibody_residue\tantigen_residue\tdistance_A\n' +
        ''.join(f"{p['antibody_chain']}\t{p['antibody_residue']}\t{p['antigen_residue']}\t{p['distance_A']}\n" for p in contacts)
    )
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
