import copy
import json
import warnings
from pathlib import Path

import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

warnings.filterwarnings("ignore")
ROOT = Path("/app")
structure = PDBParser(QUIET=True).get_structure("6UMG", str(ROOT / "data/raw/reference/6UMG.pdb"))
results = []

for label, keep in [
    ("complex_1", {"H", "L", "C", "R"}),
    ("complex_2", {"h", "l", "c", "r"}),
]:
    base = copy.deepcopy(structure[0])
    for chain in list(base):
        if chain.id not in keep:
            base.detach_child(chain.id)

    def sasa(chains):
        model = copy.deepcopy(base)
        for chain in list(model):
            if chain.id not in chains:
                model.detach_child(chain.id)
        ShrakeRupley(n_points=200).compute(model, level="M")
        values = {}
        for chain in model:
            values[chain.id] = sum(atom.sasa for residue in chain for atom in residue if residue.id[0] == " ")
        return values

    antibody_chains = {"H", "L"} if label == "complex_1" else {"h", "l"}
    receptor_chains = {"C", "R"} if label == "complex_1" else {"c", "r"}
    complex_values = sasa(keep)
    antibody_values = sasa(antibody_chains)
    receptor_values = sasa(receptor_chains)
    complex_total = sum(complex_values.values())
    antibody_total = sum(antibody_values.values())
    receptor_total = sum(receptor_values.values())
    buried = antibody_total + receptor_total - complex_total
    results.append({
        "complex": label,
        "antibody_sasa_isolated_A2": antibody_total,
        "receptor_sasa_isolated_A2": receptor_total,
        "complex_sasa_A2": complex_total,
        "total_buried_surface_A2": buried,
        "antibody_buried_A2": antibody_total - sum(complex_values[c] for c in antibody_chains),
        "receptor_buried_A2": receptor_total - sum(complex_values[c] for c in receptor_chains),
    })

frame = pd.DataFrame(results)
frame.to_csv(ROOT / "analysis/tables/erenumab_receptor_buried_sasa.csv", index=False)
print(frame.to_string(index=False))
