import json
import re
from pathlib import Path

from Bio import SeqIO
from Bio.PDB import PDBParser

ROOT = Path('/app')
PDB = ROOT / 'analysis/raw/rcsb/1iep.pdb'
UNIPROT = ROOT / 'analysis/raw/uniprot'
OUT = ROOT / 'analysis/processed/abl_structure_provenance.json'

text = PDB.read_text()
resolution = float(re.search(r'REMARK   2 RESOLUTION\.\s+([0-9.]+) ANGSTROMS', text).group(1))
dbrefs = []
for line in text.splitlines():
    if line.startswith('DBREF'):
        fields = line.split()
        dbrefs.append({'chain': fields[2], 'pdb_start': int(fields[3]),
                       'pdb_end': int(fields[4]), 'accession': fields[6],
                       'database': fields[5], 'uniprot_start': int(fields[8]),
                       'uniprot_end': int(fields[9])})

parser = PDBParser(QUIET=True)
structure = parser.get_structure('1IEP', PDB)
key_positions = [271, 286, 315, 318, 381, 382, 383]
chains = {}
for chain in next(structure.get_models()):
    residues = {r.id[1]: r for r in chain if r.id[0] == ' '}
    numbers = sorted(residues)
    internal_missing = sorted(set(range(numbers[0], numbers[-1] + 1)) - set(numbers))
    chains[chain.id] = {
        'observed_start': numbers[0], 'observed_end': numbers[-1],
        'observed_residue_count': len(numbers),
        'internal_missing_residue_numbers': internal_missing,
        'key_residues': {str(i): residues[i].resname for i in key_positions}
    }

sequences = {}
for accession in ['P00519', 'P00520']:
    record = SeqIO.read(UNIPROT / f'{accession}.fasta', 'fasta')
    sequences[accession] = str(record.seq)

human = sequences['P00519']
mouse = sequences['P00520']
positional_differences = [
    {'position': i, 'human_P00519': human[i - 1], 'mouse_P00520': mouse[i - 1]}
    for i in range(229, 516) if human[i - 1] != mouse[i - 1]
]
matching = 287 - len(positional_differences)
key_conservation = {
    str(i): {'human': human[i - 1], 'mouse': mouse[i - 1]} for i in key_positions
}
assert all(v['human'] == v['mouse'] for v in key_conservation.values())
assert all(chains[c]['internal_missing_residue_numbers'] == [] for c in chains)

result = {
    'pdb': '1IEP', 'resolution_A': resolution, 'dbrefs': dbrefs, 'chains': chains,
    'uniprot_lengths': {acc: len(seq) for acc, seq in sequences.items()},
    'same_position_identity_229_515': {'matches': matching, 'compared': 287,
                                       'differences': positional_differences},
    'key_residue_human_mouse_conservation': key_conservation,
    'note': ('1IEP DBREF identifies mouse P00520. The 229-515 comparison is positional, '
             'not a full-genome alignment; all listed catalytic/DFG positions are identical.')
}
OUT.write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2))
