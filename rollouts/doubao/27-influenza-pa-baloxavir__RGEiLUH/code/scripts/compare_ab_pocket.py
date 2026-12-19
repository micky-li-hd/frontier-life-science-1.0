#!/usr/bin/env python3
"""Compare mapped influenza A/B PA-Nter pockets and BXA coordinates."""
import json
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.SVDSuperimposer import SVDSuperimposer

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "analysis/data"
RES = ROOT / "analysis/results"
mapping = {
    int(key): value for key, value in
    json.load(open(RES / "pa_sequence_summary.json"))["A_to_B_position_map"].items()
}
amino_acids = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
parser = PDBParser(QUIET=True)


def read_chain(pdb_id):
    chain = parser.get_structure(pdb_id, str(DATA / f"{pdb_id}.pdb"))[0]["A"]
    residues = {residue.id[1]: residue for residue in chain
                if residue.id[0] == " " and residue.resname in amino_acids}
    ligand = next(residue for residue in chain if residue.resname == "E4Z")
    return residues, ligand


def heavy_atoms(residue):
    return [atom for atom in residue.get_atoms()
            if atom.element.strip().upper() != "H" and not atom.name.startswith("H")]


def ca_coordinates(residues, positions):
    return np.array([residues[position]["CA"].coord for position in positions])


def superimpose(fixed, moving):
    superposer = SVDSuperimposer()
    superposer.set(fixed, moving)
    superposer.run()
    rotation, translation = superposer.get_rotran()
    rmsd = float(np.sqrt(np.mean(np.sum((moving @ rotation + translation - fixed) ** 2, axis=1))))
    return rotation, translation, rmsd


residues_a, ligand_a = read_chain("6FS6")
residues_b, ligand_b = read_chain("6FS8")
common = [position for position in mapping
          if position in residues_a and mapping[position] in residues_b
          and "CA" in residues_a[position] and "CA" in residues_b[mapping[position]]]
fixed_common = ca_coordinates(residues_a, common)
moving_common = np.array([residues_b[mapping[position]]["CA"].coord for position in common])
rotation, translation, global_rmsd = superimpose(fixed_common, moving_common)

ligand_a_coordinates = np.array([atom.coord for atom in heavy_atoms(ligand_a)])
pocket = []
for position, residue in residues_a.items():
    residue_coordinates = np.array([atom.coord for atom in heavy_atoms(residue)])
    distances = np.linalg.norm(
        residue_coordinates[:, None, :] - ligand_a_coordinates[None, :, :], axis=2
    )
    if distances.min() <= 10 and position in common:
        pocket.append(position)
fixed_pocket = ca_coordinates(residues_a, pocket)
moving_pocket = np.array([residues_b[mapping[position]]["CA"].coord for position in pocket])
pocket_rmsd_global_fit = float(np.sqrt(np.mean(np.sum(
    (moving_pocket @ rotation + translation - fixed_pocket) ** 2, axis=1
))))
pocket_rotation, pocket_translation, pocket_rmsd = superimpose(fixed_pocket, moving_pocket)

atoms_a = {atom.name: atom.coord for atom in heavy_atoms(ligand_a)}
atoms_b = {atom.name: atom.coord for atom in heavy_atoms(ligand_b)}
atom_names = sorted(set(atoms_a) & set(atoms_b))
fixed_ligand = np.array([atoms_a[name] for name in atom_names])
moving_ligand = np.array([atoms_b[name] for name in atom_names])
aligned_ligand = moving_ligand @ pocket_rotation + pocket_translation
ligand_rmsd = float(np.sqrt(np.mean(np.sum((aligned_ligand - fixed_ligand) ** 2, axis=1))))
ligand_centroid_displacement = float(np.linalg.norm(
    aligned_ligand.mean(axis=0) - fixed_ligand.mean(axis=0)
))
contact_mapping = []
for position in [20, 21, 24, 26, 34, 36, 37, 38, 41, 80, 108, 119, 120, 130, 134]:
    b_position = mapping.get(position)
    contact_mapping.append({
        "A_position": position, "A_residue": residues_a[position].resname,
        "B_position": b_position,
        "B_residue": residues_b[b_position].resname if b_position in residues_b else None,
    })
result = {
    "A_structure": "6FS6:A", "B_structure": "6FS8:A",
    "mapped_common_CA": len(common), "global_CA_RMSD_A": global_rmsd,
    "pocket_CA_atoms": len(pocket), "pocket_CA_RMSD_A_after_global_fit": pocket_rmsd_global_fit,
    "pocket_CA_RMSD_A_after_pocket_fit": pocket_rmsd,
    "ligand_heavy_atoms": len(atom_names), "ligand_RMSD_A_after_pocket_fit": ligand_rmsd,
    "ligand_centroid_displacement_A": ligand_centroid_displacement,
    "contact_mapping": contact_mapping,
}
with open(RES / "ab_pocket_comparison.json", "w") as handle:
    json.dump(result, handle, indent=2)
print(json.dumps(result, indent=2))
