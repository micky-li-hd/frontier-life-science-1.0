#!/usr/bin/env python3
"""Summarize raw PDB mmCIF metadata without reading publication conclusions."""
import json
import re
from pathlib import Path

import gemmi

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "analysis" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

rows = []
for path in sorted(RAW.glob("*.cif.gz")):
    doc = gemmi.cif.read(str(path))
    block = doc.sole_block()

    def values(category, field):
        item = block.find_values(f"_{category}.{field}")
        return list(item) if item else []

    chem_ids = values("chem_comp", "id")
    chem_names = values("chem_comp", "name")
    chem_formulas = values("chem_comp", "formula")
    chemicals = []
    for cid, name, formula in zip(chem_ids, chem_names, chem_formulas):
        if cid != "HOH":
            chemicals.append({"id": cid, "name": name, "formula": formula})

    sequences = values("entity_poly", "pdbx_seq_one_letter_code_can")
    descriptions = values("entity", "pdbx_description")
    species = values("entity_src_gen", "pdbx_gene_src_scientific_name")
    if not species:
        species = values("entity_src_nat", "pdbx_organism_scientific")
    row = {
        "pdb_id": path.name.split(".")[0],
        "resolution": values("refine", "ls_d_res_high"),
        "chemicals": chemicals,
        "descriptions": descriptions,
        "species": sorted(set(species)),
        "polymer_lengths": [len("".join(s.split())) for s in sequences],
        "polymer_sequences": ["".join(s.split()) for s in sequences],
    }
    rows.append(row)

with (OUT / "structure_inventory.json").open("w") as handle:
    json.dump(rows, handle, indent=2)

xb2_text = (RAW / "XB2.cif").read_text()
def scalar(field):
    match = re.search(rf"^{re.escape(field)}\s+(.+)$", xb2_text, re.MULTILINE)
    if not match:
        raise RuntimeError(f"Missing {field} in XB2.cif")
    return match.group(1).strip().strip('"')

ligand = {
    "id": scalar("_chem_comp.id"),
    "name": scalar("_chem_comp.name"),
    "formula": scalar("_chem_comp.formula"),
    "formula_weight": float(scalar("_chem_comp.formula_weight")),
}
with (OUT / "xb2_identity.json").open("w") as handle:
    json.dump(ligand, handle, indent=2)
print("ligand identity:", ligand)

for row in rows:
    drugs = [c for c in row["chemicals"] if "mavacamt" in c["name"].lower() or c["id"] == "XB2"]
    print(row["pdb_id"], "resolution", row["resolution"], "species", row["species"],
          "lengths", row["polymer_lengths"], "drug", drugs)
    print("  descriptions:", row["descriptions"])
    print("  ligands:", [(c["id"], c["name"]) for c in row["chemicals"]
                         if c["id"] in {d["id"] for d in drugs} | {"ADP", "ATP", "VO4", "BEF", "MG", "ACT"}])
