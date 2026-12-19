#!/usr/bin/env python3
"""Extract amlodipine/benidipine contacts from experimental human Cav1.2 structures."""
import csv
import json
from collections import defaultdict
from pathlib import Path

import gemmi

CAV12_SEQ = "".join(Path("data/raw/uniprot_Q13936.fasta").read_text().splitlines()[1:])
NIF_MAP = {}
with open("analysis/tables/nifedipine_pocket_sequence_mapping.tsv") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        NIF_MAP[int(row["Cav1.2_human_pos"])] = row["rabbit_residue_1letter"]

structures = {"8WE8": "6UB", "8HMB": "A1AC8"}
all_contacts = []
for pdb, ligand_comp in structures.items():
    st = gemmi.read_structure(f"data/raw/pdb_{pdb}.cif")
    model = st[0]
    ns = gemmi.NeighborSearch(model, st.cell, 5.0).populate()
    ligand_atoms = []
    ligand_count = 0
    for chain in model:
        for residue in chain:
            if residue.name == ligand_comp:
                ligand_count += 1
                for atom in residue:
                    ligand_atoms.append(atom)
    print(f"\n{pdb} {ligand_comp}: {ligand_count} ligand residues, {len(ligand_atoms)} atoms")
    contacts = defaultdict(list)
    for atom in ligand_atoms:
        for mark in ns.find_atoms(atom.pos, "\0", radius=5.0):
            cra = mark.to_cra(model)
            residue = cra.residue
            if residue is None or not gemmi.find_tabulated_residue(residue.name).is_amino_acid():
                continue
            distance = st.cell.find_nearest_image(atom.pos, cra.atom.pos, gemmi.Asu.Any).dist()
            key = (cra.chain.name, residue.seqid.num, residue.name)
            contacts[key].append(distance)
    for (chain, pos, resname), distances in sorted(contacts.items(), key=lambda kv: min(kv[1])):
        one = gemmi.find_tabulated_residue(resname).one_letter_code
        canonical = CAV12_SEQ[pos - 1] if 1 <= pos <= len(CAV12_SEQ) else None
        row = {
            "pdb": pdb, "ligand_comp": ligand_comp, "chain": chain,
            "auth_pos": pos, "residue": resname, "one_letter": one,
            "uniprot_q13936_at_same_pos": canonical,
            "matches_canonical_if_same_numbering": one == canonical,
            "min_distance_A": round(min(distances), 3),
            "atom_pairs_within_5A": len(distances),
            "in_nifedipine_cav1_1_contact_set": pos in NIF_MAP,
        }
        all_contacts.append(row)
        print(row)

with open("analysis/tables/human_cav12_dhp_contacts.tsv", "w", newline="") as handle:
    fields = list(all_contacts[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(all_contacts)

summary = {}
for pdb in structures:
    rows = [r for r in all_contacts if r["pdb"] == pdb]
    summary[pdb] = {
        "contact_residues": len(rows),
        "matches_uniprot_at_same_numbering": sum(r["matches_canonical_if_same_numbering"] for r in rows),
        "overlap_nifedipine_contacts": sum(r["in_nifedipine_cav1_1_contact_set"] for r in rows),
        "overlap_positions": [r["auth_pos"] for r in rows if r["in_nifedipine_cav1_1_contact_set"]],
    }
Path("analysis/tables/human_dhp_site_summary.json").write_text(json.dumps(summary, indent=2))
print("\nSUMMARY", json.dumps(summary, indent=2))
