#!/usr/bin/env python3
"""Verify CFTR construct numbering and measure modeled VX7–Phe312 distances."""
from __future__ import annotations
import hashlib, json, warnings
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser

warnings.filterwarnings('ignore')
ROOT = Path('/app/analysis/raw')
OUT = Path('/app/analysis/structure_results.json')
uni = json.loads((ROOT / 'P13569.json').read_text())
uni_seq = uni['sequence']['value']
entries = json.loads((ROOT / 'rcsb_ivacaftor_entries.json').read_text())

results = {
    'uniprot': {
        'accession': 'P13569', 'length': len(uni_seq),
        'residues_300_320': {str(i): uni_seq[i-1] for i in range(300, 321)},
        'tm5_feature': {'start': 299, 'end': 319, 'type': 'Transmembrane', 'description': 'Helical; Name=5'},
        'sha256': hashlib.sha256((ROOT / 'P13569.json').read_bytes()).hexdigest(),
    },
    'structures': {},
}

for pdb in ['6O2P', '8EIQ']:
    entity_seq = entries[pdb]['polymers']['1']['entity_poly']['pdbx_seq_one_letter_code_can']
    if pdb == '6O2P':
        expected = list(uni_seq)
        expected[1370] = 'Q'  # E1371Q; canonical residue 1371
        expected = ''.join(expected) + 'SNSLEVLFQ'
        construct = 'E1371Q plus C-terminal SNSLEVLFQ tail; residues 1-1370 and 1372-1480 match P13569'
    else:
        expected = uni_seq[:507] + uni_seq[508:]  # delete Phe508
        expected = list(expected)
        expected[1369] = 'Q'  # canonical E1371 after upstream F508 deletion
        expected = ''.join(expected)
        construct = 'F508del plus E1371Q (entity metadata labels the latter E1370Q after deletion numbering)'
    assert entity_seq == expected, (pdb, 'unexpected construct sequence')
    assert uni_seq[311] == 'F'

    model = PDBParser(QUIET=True).get_structure(pdb, str(ROOT / f'{pdb}.pdb'))[0]
    ligand_residues = []
    f312_residues = []
    for chain in model:
        for residue in chain:
            if residue.resname == 'VX7':
                ligand_residues.append((chain, residue))
            if residue.id[0] == ' ' and residue.id[1] == 312:
                assert residue.resname == 'PHE'
                f312_residues.append((chain, residue))
    assert len(ligand_residues) == 1 and len(f312_residues) == 1
    lchain, ligand = ligand_residues[0]
    fchain, f312 = f312_residues[0]
    ligand_atoms = list(ligand.get_atoms())

    neighbors = []
    for chain in model:
        for residue in chain:
            if residue.id[0] != ' ':
                continue
            atoms = list(residue.get_atoms())
            if not atoms:
                continue
            best = None
            for latom in ligand_atoms:
                for atom in atoms:
                    distance = float(np.linalg.norm(latom.coord - atom.coord))
                    if best is None or distance < best['distance_A']:
                        best = {'distance_A': distance, 'ligand_atom': latom.name,
                                'protein_atom': atom.name}
            if best['distance_A'] <= 6.0:
                neighbors.append({'chain': chain.id, 'resseq': residue.id[1],
                                  'resname': residue.resname, **best})
    neighbors.sort(key=lambda x: x['distance_A'])
    f312_contact = next(x for x in neighbors if x['resseq'] == 312)
    results['structures'][pdb] = {
        'construct': construct,
        'sequence_verified_against_P13569': True,
        'resolution_A': entries[pdb]['entry']['rcsb_entry_info']['resolution_combined'],
        'ligand': 'VX7 = ivacaftor',
        'ligand_auth_chain': lchain.id,
        'F312': {'chain': fchain.id, 'resname': f312.resname, **f312_contact},
        'residues_with_any_heavy_atom_within_6A': neighbors,
        'pdb_sha256': hashlib.sha256((ROOT / f'{pdb}.pdb').read_bytes()).hexdigest(),
    }

set6 = {x['resseq'] for x in results['structures']['6O2P']['residues_with_any_heavy_atom_within_6A']}
set8 = {x['resseq'] for x in results['structures']['8EIQ']['residues_with_any_heavy_atom_within_6A']}
results['pocket_comparison'] = {
    'common_residues_within_6A': sorted(set6 & set8),
    'only_6O2P': sorted(set6 - set8),
    'only_8EIQ': sorted(set8 - set6),
    'interpretation': 'Coordinate proximity only; no affinity or mutant binding is inferred.',
}
OUT.write_text(json.dumps(results, indent=2) + '\n')
print('wrote', OUT)
for pdb, rec in results['structures'].items():
    print(pdb, rec['construct'])
    print(' resolution', rec['resolution_A'], 'F312 contact', rec['F312'])
    print(' pocket:', ', '.join(f"{x['resname']}{x['resseq']}({x['distance_A']:.2f})" for x in rec['residues_with_any_heavy_atom_within_6A']))
print('common pocket residues', results['pocket_comparison']['common_residues_within_6A'])
