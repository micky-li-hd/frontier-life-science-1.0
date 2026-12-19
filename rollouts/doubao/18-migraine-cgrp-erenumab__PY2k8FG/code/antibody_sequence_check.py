import hashlib
import json
from pathlib import Path

from Bio.Data.PDBData import protein_letters_3to1

ROOT = Path("/app")
sequences = {}
for pdb in ["6UMG", "6UMH", "6UMI", "6UMJ"]:
    path = ROOT / f"data/raw/reference/{pdb}.pdb"
    chains = {}
    for line in path.read_text().splitlines():
        if not line.startswith("SEQRES"):
            continue
        chain = line[11]
        residues = line[19:].split()
        chains.setdefault(chain, []).extend(residues)
    sequences[pdb] = {chain: "".join(protein_letters_3to1.get(residue, "X") for residue in residues) for chain, residues in chains.items()}

canonical = {}
for chain, sequence in sequences["6UMG"].items():
    if chain.upper() == "H":
        canonical["heavy"] = sequence
    elif chain.upper() == "L":
        canonical["light"] = sequence

rows = []
for pdb, chains in sequences.items():
    for chain, sequence in chains.items():
        role = None
        for candidate, reference in canonical.items():
            if len(sequence) >= 200 and sequence == reference:
                role = candidate
            elif len(sequence) >= 200 and sequence[:190] == reference[:190]:
                role = candidate + "_same_first190"
        if role:
            rows.append({"pdb": pdb, "chain": chain, "length": len(sequence), "role": role, "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest()})

for row in rows:
    print(row)
(ROOT / "analysis/tables/erenumab_sequence_check.json").write_text(json.dumps({"canonical_lengths": {k: len(v) for k, v in canonical.items()}, "rows": rows}, indent=2) + "\n")
