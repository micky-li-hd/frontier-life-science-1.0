import copy
import json
import warnings
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

from analyze_structure import contact_pairs, residue_key

warnings.filterwarnings("ignore")
ROOT = Path("/app")
structure = PDBParser(QUIET=True).get_structure("6UMG", str(ROOT / "data/raw/reference/6UMG.pdb"))
model = structure[0]
results = []
for label, antibody_chains, receptor_chains, excluded in [
    ("complex_1", {"H", "L"}, {"C", "R"}, {("C", 21), ("C", 22)}),
    ("complex_2", {"h", "l"}, {"c", "r"}, {("c", 21), ("c", 22)}),
]:
    pairs = [
        (a, b, d) for a, b, d in contact_pairs(model, antibody_chains, receptor_chains, 4.5)
        if (b.parent.parent.id, b.parent.id[1]) not in excluded
    ]
    close = [pair for pair in pairs if pair[2] <= 3.5]
    receptor_residues = {residue_key(b.parent) for _, b, _ in pairs}
    antibody_residues = {residue_key(a.parent) for a, _, _ in pairs}
    by_chain = defaultdict(int)
    for a, b, _ in pairs:
        by_chain[f"{a.parent.parent.id}-{b.parent.parent.id}"] += 1
    result = {
        "complex": label,
        "excluded_cloning_residues": [f"{chain}:{number}" for chain, number in sorted(excluded)],
        "atom_pairs_4.5A_native_receptor": len(pairs),
        "atom_pairs_3.5A_native_receptor": len(close),
        "antibody_interface_residues": len(antibody_residues),
        "native_receptor_interface_residues": len(receptor_residues),
        "contacts_by_chain_pair": dict(by_chain),
        "native_receptor_interface_list": sorted(receptor_residues),
    }
    results.append(result)
    print(label, json.dumps({k: v for k, v in result.items() if not k.endswith("list")}, indent=2))

    base = copy.deepcopy(model)
    for chain in list(base):
        if chain.id not in antibody_chains | receptor_chains:
            base.detach_child(chain.id)
    for chain_id, number in excluded:
        if (" ", number, " ") in base[chain_id]:
            base[chain_id].detach_child((" ", number, " "))

    def sasa(chains):
        selected = copy.deepcopy(base)
        for chain in list(selected):
            if chain.id not in chains:
                selected.detach_child(chain.id)
        ShrakeRupley(n_points=200).compute(selected, level="M")
        return sum(atom.sasa for chain in selected for residue in chain for atom in residue if residue.id[0] == " ")

    antibody_total = sasa(antibody_chains)
    receptor_total = sasa(receptor_chains)
    complex_total = sasa(antibody_chains | receptor_chains)
    buried = antibody_total + receptor_total - complex_total
    result["native_receptor_buried_sasa_A2"] = buried
    print("native receptor buried SASA", buried)

(ROOT / "analysis/tables/native_interface_summary.json").write_text(json.dumps(results, indent=2) + "\n")
