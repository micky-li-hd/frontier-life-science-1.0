#!/usr/bin/env python3
"""Identify direct XB2-protein contacts and map bovine residues to human MYH7."""
import json
from pathlib import Path

import gemmi
from Bio import Align

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "analysis" / "tables"
human = "".join(line.strip() for line in (ROOT / "data/raw/P12883.fasta").read_text().splitlines()
                if not line.startswith(">"))

aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5

inventory = {r["pdb_id"]: r for r in json.loads((OUT / "structure_inventory.json").read_text())}
results = []
for pdb_id in ["8QYR", "8QYQ", "9GZ1", "9GZ2", "9YP9", "9YR7"]:
    path = RAW / f"{pdb_id}.cif.gz"
    st = gemmi.read_structure(str(path))
    st.remove_alternative_conformations()
    model = st[0]
    xb2 = []
    for chain in model:
        for res in chain:
            if res.name == "XB2":
                for atom in res:
                    if atom.element != gemmi.Element("H"):
                        xb2.append((chain.name, res.seqid.num, atom))
    if not xb2:
        continue
    print(f"\n=== {pdb_id}: {len(xb2)} XB2 heavy atoms")
    center = gemmi.Position(
        sum(a.pos.x for _, _, a in xb2) / len(xb2),
        sum(a.pos.y for _, _, a in xb2) / len(xb2),
        sum(a.pos.z for _, _, a in xb2) / len(xb2),
    )
    chain_info = []
    for chain in model:
        protein_res = [r for r in chain if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if len(protein_res) > 50:
            nums = [r.seqid.num for r in protein_res]
            print(f"protein chain {chain.name}: {len(protein_res)} residues, auth numbering {min(nums)}-{max(nums)}")
            chain_info.append(chain.name)
    contacts = []
    for chain in model:
        for res in chain:
            if not gemmi.find_tabulated_residue(res.name).is_amino_acid():
                continue
            min_dist = None
            for atom in res:
                if atom.element == gemmi.Element("H"):
                    continue
                for _, _, lig_atom in xb2:
                    d = atom.pos.dist(lig_atom.pos)
                    if min_dist is None or d < min_dist:
                        min_dist = d
            if min_dist is not None and min_dist <= 5.0:
                contacts.append({"chain": chain.name, "residue": res.name, "number": res.seqid.num,
                                 "min_distance_A": round(min_dist, 3)})
    contacts.sort(key=lambda r: (r["chain"], r["number"]))
    print("contacts <=5 A:", [(r["chain"], r["residue"] + str(r["number"]), r["min_distance_A"]) for r in contacts])
    nuc_dist = []
    for chain in model:
        for res in chain:
            if res.name in {"ADP", "ATP", "BEF", "VO4", "MG", "PO4"}:
                ds = [atom.pos.dist(la.pos) for atom in res if atom.element != gemmi.Element("H")
                      for _, _, la in xb2]
                if ds:
                    nuc_dist.append((res.name, res.seqid.num, round(min(ds), 2)))
    print("nearest nucleotide-site ligand distances:", nuc_dist)
    results.append({"pdb_id": pdb_id, "chains": chain_info, "contacts_5A": contacts,
                    "nucleotide_ligand_min_distances": nuc_dist})

(OUT / "structure_contacts.json").write_text(json.dumps(results, indent=2))
