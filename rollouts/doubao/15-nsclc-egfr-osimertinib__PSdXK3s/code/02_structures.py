#!/usr/bin/env python3
import json
import math
from pathlib import Path
import numpy as np

PDB = Path('/app/data/pdb')
OUT = Path('/app/analysis/structures')
OUT.mkdir(parents=True, exist_ok=True)
IDS = ['4ZAU', '6JXT', '6JWL', '6JX0', '6LUD']
KEY_RESIDUES = {718, 745, 766, 768, 770, 790, 792, 793, 794, 797, 800, 858}

def parse_pdb(path):
    protein, ligand, seqadv, title = [], [], [], []
    seen = set()
    for line in path.read_text().splitlines():
        if line.startswith('TITLE'):
            title.append(line[10:80].strip())
        elif line.startswith('SEQADV'):
            seqadv.append(line.rstrip())
        if not line.startswith(('ATOM  ', 'HETATM')):
            continue
        atom_name = line[12:16].strip()
        altloc = line[16]
        resname = line[17:20].strip()
        chain = line[21]
        try:
            resseq = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        except ValueError:
            continue
        element = line[76:78].strip().upper() if len(line) >= 78 else atom_name[0]
        if element == 'H':
            continue
        if altloc not in (' ', 'A'):
            continue
        key = (chain, resseq, line[26], resname, atom_name)
        if key in seen:
            continue
        seen.add(key)
        record = {'chain': chain, 'resseq': resseq, 'icode': line[26], 'resname': resname,
                  'atom': atom_name, 'xyz': xyz, 'occupancy': float(line[54:60] or 1)}
        if resname == 'YY3' and chain == 'A':
            ligand.append(record)
        elif line.startswith('ATOM  ') and chain == 'A':
            protein.append(record)
    return protein, ligand, seqadv, ' '.join(title)

results = {}
contact_rows = []
for pdb_id in IDS:
    protein, ligand, seqadv, title = parse_pdb(PDB / f'{pdb_id}.pdb')
    if not ligand:
        raise RuntimeError(f'No YY3 ligand atoms in {pdb_id}')
    by_residue = {}
    for atom in protein:
        key = (atom['chain'], atom['resseq'], atom['icode'], atom['resname'])
        by_residue.setdefault(key, []).append(atom)
    contacts = []
    for residue, atoms in by_residue.items():
        protein_xyz = np.stack([a['xyz'] for a in atoms])
        ligand_xyz = np.stack([a['xyz'] for a in ligand])
        delta = protein_xyz[:, None, :] - ligand_xyz[None, :, :]
        distances = np.sqrt(np.sum(delta * delta, axis=2))
        min_index = np.unravel_index(np.argmin(distances), distances.shape)
        distance = float(distances[min_index])
        if distance <= 5.0:
            pa, la = atoms[min_index[0]], ligand[min_index[1]]
            row = {'pdb_id': pdb_id, 'chain': residue[0], 'resseq': residue[1],
                   'resname': residue[3], 'minimum_distance_A': distance,
                   'protein_atom': pa['atom'], 'ligand_atom': la['atom']}
            contacts.append(row)
            contact_rows.append(row)
    contacts.sort(key=lambda r: r['minimum_distance_A'])
    key_contacts = [r for r in contacts if r['resseq'] in KEY_RESIDUES and r['minimum_distance_A'] <= 4.0]
    cys797 = [r for r in contacts if r['resseq'] == 797 and r['resname'] in {'CYS', 'SER'}]
    results[pdb_id] = {
        'title': title,
        'seqadv': seqadv,
        'ligand_heavy_atoms': len(ligand),
        'ligand_mean_occupancy': float(np.mean([a['occupancy'] for a in ligand])),
        'residues_within_4A': sum(r['minimum_distance_A'] <= 4.0 for r in contacts),
        'minimum_ligand_protein_distance_A': min(r['minimum_distance_A'] for r in contacts),
        'key_contacts_within_4A': key_contacts,
        'cys_or_ser797_contacts_within_5A': cys797,
        'all_contacts_within_5A': contacts,
    }
    print(f"\n{pdb_id}: {title}")
    print(f"ligand atoms={len(ligand)}, mean occupancy={results[pdb_id]['ligand_mean_occupancy']:.3f}, "
          f"residues <=4A={results[pdb_id]['residues_within_4A']}")
    for row in key_contacts:
        print(f"  {row['resname']}{row['resseq']} {row['protein_atom']} -- {row['ligand_atom']}: "
              f"{row['minimum_distance_A']:.2f} A")
    if cys797:
        print('  residue797:', json.dumps(cys797))

with open(OUT / 'structure_contacts.json', 'w') as handle:
    json.dump(results, handle, indent=2)
with open(OUT / 'structure_contacts.csv', 'w') as handle:
    handle.write('pdb_id,chain,resseq,resname,protein_atom,ligand_atom,minimum_distance_A\n')
    for row in contact_rows:
        handle.write(f"{row['pdb_id']},{row['chain']},{row['resseq']},{row['resname']},"
                     f"{row['protein_atom']},{row['ligand_atom']},{row['minimum_distance_A']:.6f}\n")
