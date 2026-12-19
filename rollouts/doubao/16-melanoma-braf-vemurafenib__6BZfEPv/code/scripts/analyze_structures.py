#!/usr/bin/env python3
"""Verify vemurafenib identity and inspect ligand contacts in PDB 3OG7 and 4RZV."""

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "analysis" / "tables"


def residue_position(residue) -> int | None:
    try:
        return int(residue.id[1])
    except (TypeError, ValueError):
        return None


def analyze_structure(entry: str) -> dict:
    path = RAW / "structures" / f"{entry}.cif"
    dictionary = MMCIF2Dict(str(path))
    resolution = dictionary.get("_refine.ls_d_res_high", [None])[0]
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(entry, str(path))
    model = next(structure.get_models())

    protein_atoms = []
    atom_residue = []
    residues = []
    for chain in model:
        for residue in chain:
            if residue.id[0] != " ":
                continue
            position = residue_position(residue)
            if position is None:
                continue
            residues.append((chain.id, position, residue.resname, residue))
            for atom in residue:
                if atom.element == "H":
                    continue
                protein_atoms.append(atom.coord)
                atom_residue.append((chain.id, position, residue.resname))
    protein_atoms = np.asarray(protein_atoms)
    tree = cKDTree(protein_atoms)

    variants = []
    for chain_id, position, resname, _ in residues:
        if position in {509, 600}:
            variants.append({"chain": chain_id, "position": position, "residue": resname})

    ligands = []
    contact_rows = []
    for chain in model:
        for residue in chain:
            if residue.resname != "032":
                continue
            ligand_atoms = [atom for atom in residue if atom.element != "H"]
            ligand_coords = np.asarray([atom.coord for atom in ligand_atoms])
            neighbor_lists = tree.query_ball_point(ligand_coords, r=5.0)
            distances = defaultdict(list)
            for ligand_index, neighbors in enumerate(neighbor_lists):
                for atom_index in neighbors:
                    distance = float(np.linalg.norm(ligand_coords[ligand_index] - protein_atoms[atom_index]))
                    key = atom_residue[atom_index]
                    distances[key].append(distance)
                    if distance <= 4.0:
                        contact_rows.append(
                            {
                                "entry": entry,
                                "ligand_chain": chain.id,
                                "protein_chain": key[0],
                                "position": key[1],
                                "residue": key[2],
                                "distance_A": distance,
                            }
                        )
            contacts = []
            for (protein_chain, position, resname), values in distances.items():
                contacts.append(
                    {
                        "protein_chain": protein_chain,
                        "position": position,
                        "residue": resname,
                        "minimum_heavy_atom_distance_A": float(min(values)),
                        "atom_pairs_within_4A": int(sum(v <= 4.0 for v in values)),
                        "atom_pairs_within_5A": len(values),
                    }
                )
            contacts.sort(key=lambda row: row["minimum_heavy_atom_distance_A"])
            distance_to_600 = []
            for atom_index, (protein_chain, position, resname) in enumerate(atom_residue):
                if position == 600:
                    distance_to_600.extend(
                        float(np.linalg.norm(coord - protein_atoms[atom_index])) for coord in ligand_coords
                    )
            ligands.append(
                {
                    "ligand_chain": chain.id,
                    "ligand_heavy_atoms": len(ligand_atoms),
                    "contacts_within_5A": contacts,
                    "minimum_distance_to_residue600_A": float(min(distance_to_600)) if distance_to_600 else None,
                }
            )

    # Unique residue-level contact summary across all ligand copies.
    residue_summary = {}
    for row in contact_rows:
        key = f"{row['protein_chain']}:{row['residue']}{row['position']}"
        residue_summary.setdefault(key, []).append(row["distance_A"])
    summary = [
        {
            "residue": key,
            "minimum_distance_A": float(min(values)),
            "n_atom_pairs_within_4A": len(values),
        }
        for key, values in sorted(residue_summary.items())
    ]

    return {
        "entry": entry,
        "resolution_A": float(resolution) if resolution not in {None, "?"} else None,
        "residues_509_and_600_observed": variants,
        "ligands": ligands,
        "residue_contacts_within_4A_any_copy": summary,
    }


def main() -> None:
    result = {entry: analyze_structure(entry) for entry in ["3OG7", "4RZV"]}
    with (OUT / "structure_contacts.json").open("w") as handle:
        json.dump(result, handle, indent=2)
    for entry, analysis in result.items():
        print(f"\n{entry}: resolution={analysis['resolution_A']} A")
        print("variants:", analysis["residues_509_and_600_observed"])
        for ligand in analysis["ligands"]:
            print(
                "ligand", ligand["ligand_chain"],
                "atoms", ligand["ligand_heavy_atoms"],
                "min distance to 600", ligand["minimum_distance_to_residue600_A"],
            )
            print("top contacts:")
            for row in ligand["contacts_within_5A"][:20]:
                print(
                    f"  {row['protein_chain']}:{row['residue']}{row['position']} "
                    f"min={row['minimum_heavy_atom_distance_A']:.3f} "
                    f"<=4A pairs={row['atom_pairs_within_4A']}"
                )


if __name__ == "__main__":
    main()
