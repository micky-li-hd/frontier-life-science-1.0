#!/usr/bin/env python3
"""Extract C5U contacts from 6JP5 and map rabbit Cav1.1 positions to human channels."""
import csv
import json
from collections import defaultdict
from pathlib import Path

import gemmi
import requests
from Bio import Align
from Bio.Align import substitution_matrices

RAW = Path("data/raw")
TABLES = Path("analysis/tables")
TABLES.mkdir(parents=True, exist_ok=True)

accessions = {"Cav1.1_rabbit": "P07293", "Cav1.2_human": "Q13936",
              "Cav1.3_human": "Q01668", "Cav1.1_human": "Q13698",
              "Cav1.4_human": "O60840"}
sequences = {}
for label, accession in accessions.items():
    path = RAW / f"uniprot_{accession}.fasta"
    if not path.exists():
        response = requests.get(f"https://rest.uniprot.org/uniprotkb/{accession}.json", timeout=60)
        response.raise_for_status()
        record = response.json()
        sequence = record["sequence"]["value"]
        name = record.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", "")
        (RAW / f"uniprot_{accession}.json").write_text(json.dumps(record, indent=2))
        path.write_text(f">{accession} {name}\n{sequence}\n")
    sequences[label] = "".join(path.read_text().splitlines()[1:])

structure = gemmi.read_structure(str(RAW / "pdb_6JP5.cif"))
model = structure[0]
neighbors = gemmi.NeighborSearch(model, structure.cell, 5.0).populate()
ligand_atoms = []
for chain in model:
    for residue in chain:
        if residue.name == "C5U":
            for atom in residue:
                ligand_atoms.append(atom)

contacts = defaultdict(list)
for atom in ligand_atoms:
    marks = neighbors.find_atoms(atom.pos, "\0", radius=5.0)
    for mark in marks:
        cra = mark.to_cra(model)
        residue = cra.residue
        if residue is None or not gemmi.find_tabulated_residue(residue.name).is_amino_acid():
            continue
        distance = structure.cell.find_nearest_image(atom.pos, cra.atom.pos, gemmi.Asu.Any).dist()
        key = (cra.chain.name, residue.seqid.num, residue.name)
        contacts[key].append((distance, atom.name, cra.atom.name))

contact_rows = []
for (chain, position, residue_name), observations in contacts.items():
    minimum = min(x[0] for x in observations)
    contact_rows.append({
        "chain": chain, "rabbit_cav1a_pos": position, "rabbit_residue": residue_name,
        "min_distance_A": round(minimum, 3), "atom_pairs_within_5A": len(observations),
        "closest_ligand_atom": min(observations)[1],
        "closest_protein_atom": min(observations)[2],
    })
contact_rows.sort(key=lambda row: row["min_distance_A"])
with (TABLES / "nifedipine_6JP5_contacts.tsv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(contact_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(contact_rows)

aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5
rabbit = sequences["Cav1.1_rabbit"]
maps = {}
alignment_stats = {}
for label, sequence in sequences.items():
    alignment = aligner.align(rabbit, sequence)[0]
    mapping = {}
    aligned_pairs = 0
    identical = 0
    for (rstart, rend), (tstart, tend) in zip(*alignment.aligned):
        if rend - rstart != tend - tstart:
            raise RuntimeError("unaligned block contains gaps")
        for offset in range(rend - rstart):
            rpos = rstart + offset + 1
            tpos = tstart + offset + 1
            mapping[rpos] = tpos
            aligned_pairs += 1
            identical += rabbit[rpos - 1] == sequence[tpos - 1]
    maps[label] = mapping
    alignment_stats[label] = {
        "aligned_pairs": aligned_pairs,
        "identical_aligned_positions": identical,
        "identity_over_aligned_pairs": identical / aligned_pairs,
        "target_length": len(sequence),
        "alignment_score": alignment.score,
    }

pocket_rows = []
for contact in contact_rows:
    if contact["chain"] != "A":
        continue
    rpos = contact["rabbit_cav1a_pos"]
    row = dict(contact)
    rabbit_one_letter = gemmi.find_tabulated_residue(row["rabbit_residue"]).one_letter_code
    row["rabbit_residue_1letter"] = rabbit_one_letter
    for label in sequences:
        tpos = maps[label].get(rpos)
        row[f"{label}_pos"] = tpos
        row[f"{label}_residue"] = sequences[label][tpos - 1] if tpos else None
    pocket_rows.append(row)
with (TABLES / "nifedipine_pocket_sequence_mapping.tsv").open("w", newline="") as handle:
    fields = list(pocket_rows[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(pocket_rows)

summary = {"alignment_stats": alignment_stats, "contact_count": len(contact_rows),
           "chain_A_contact_count": len(pocket_rows), "pocket_identity": {}}
for label in sequences:
    if label == "Cav1.1_rabbit":
        continue
    mapped = [row for row in pocket_rows if row[f"{label}_pos"] is not None]
    same = sum(row["rabbit_residue_1letter"] == row[f"{label}_residue"] for row in mapped)
    summary["pocket_identity"][label] = {
        "mapped_contacts": len(mapped), "identical": same,
        "fraction_identical": same / len(mapped) if mapped else None,
        "nonidentical": [
            {"rabbit": f"{row['rabbit_residue']}{row['rabbit_cav1a_pos']}",
             "target": f"{row[f'{label}_residue']}{row[f'{label}_pos']}"}
            for row in mapped if row["rabbit_residue_1letter"] != row[f"{label}_residue"]
        ],
    }
(TABLES / "cav_pocket_conservation.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
print("\nPocket mapping:")
for row in pocket_rows:
    print(row["rabbit_residue"] + str(row["rabbit_cav1a_pos"]),
          "dist", row["min_distance_A"],
          "Cav1.2", str(row["Cav1.2_human_residue"]) + str(row["Cav1.2_human_pos"]),
          "Cav1.3", str(row["Cav1.3_human_residue"]) + str(row["Cav1.3_human_pos"]),
          "Cav1.4", str(row["Cav1.4_human_residue"]) + str(row["Cav1.4_human_pos"]))
