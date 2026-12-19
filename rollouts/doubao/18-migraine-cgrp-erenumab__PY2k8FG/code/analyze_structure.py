import json
import math
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.NeighborSearch import NeighborSearch
from Bio.SVDSuperimposer import SVDSuperimposer

warnings.filterwarnings("ignore")

ROOT = Path("/app")
REF = ROOT / "data/raw/reference"
OUT = ROOT / "analysis/tables"
OUT.mkdir(parents=True, exist_ok=True)
PARSER = PDBParser(QUIET=True)


def protein_atoms(model, chains):
    atoms = []
    for chain in model:
        if chain.id not in chains:
            continue
        for residue in chain:
            if residue.id[0] != " ":
                continue
            for atom in residue:
                if atom.element != "H":
                    atoms.append(atom)
    return atoms


def residue_key(residue):
    return f"{residue.parent.id}:{residue.resname}{residue.id[1]}{residue.id[2].strip()}"


def contact_pairs(model, first_chains, second_chains, cutoff):
    first = protein_atoms(model, first_chains)
    second = protein_atoms(model, second_chains)
    search = NeighborSearch(second)
    pairs = []
    for atom in first:
        for other in search.search(atom.coord, cutoff, level="A"):
            distance = float(np.linalg.norm(atom.coord - other.coord))
            if distance <= cutoff:
                pairs.append((atom, other, distance))
    return pairs


def common_ca(receptor_model, receptor_chain, target_model, target_chain):
    source = {}
    target = {}
    for chain, store, model in [(receptor_chain, source, receptor_model), (target_chain, target, target_model)]:
        for residue in model[chain]:
            if residue.id[0] == " " and "CA" in residue:
                store[(residue.id[1], residue.id[2])] = residue
    keys = sorted(set(source) & set(target))
    fixed = np.array([source[key]["CA"].coord for key in keys])
    moving = np.array([target[key]["CA"].coord for key in keys])
    same_names = sum(source[key].resname == target[key].resname for key in keys)
    return keys, fixed, moving, same_names


def transform_atoms(model, chains, rotation, translation):
    transformed = []
    for chain in model:
        if chain.id not in chains:
            continue
        for residue in chain:
            if residue.id[0] != " ":
                continue
            for atom in residue:
                if atom.element == "H":
                    continue
                xyz = np.dot(atom.coord, rotation) + translation
                transformed.append((chain.id, residue, atom, xyz))
    return transformed


def main():
    complex_path = REF / "6UMG.pdb"
    structure = PARSER.get_structure("6UMG", str(complex_path))
    model = structure[0]
    results = {"pdb": "6UMG", "complexes": [], "cgrp_overlaps": []}
    interface_rows = []
    polar_rows = []

    for antibody_chains, receptor_chains, label in [
        ({"H", "L"}, {"C", "R"}, "complex_1"),
        ({"h", "l"}, {"c", "r"}, "complex_2"),
    ]:
        pairs = contact_pairs(model, antibody_chains, receptor_chains, 4.5)
        close = [pair for pair in pairs if pair[2] <= 3.5]
        antibody_residues = {residue_key(atom.parent) for atom, _, _ in pairs}
        receptor_residues = {residue_key(other.parent) for _, other, _ in pairs}
        antibody_close = {residue_key(atom.parent) for atom, _, _ in close}
        receptor_close = {residue_key(other.parent) for _, other, _ in close}
        by_chain = defaultdict(int)
        for atom, other, distance in pairs:
            by_chain[f"{atom.parent.parent.id}-{other.parent.parent.id}"] += 1
        polar = []
        for atom, other, distance in pairs:
            if atom.element in {"N", "O"} and other.element in {"N", "O"} and distance <= 3.5:
                polar.append({
                    "complex": label,
                    "antibody_residue": residue_key(atom.parent),
                    "antibody_atom": atom.name,
                    "receptor_residue": residue_key(other.parent),
                    "receptor_atom": other.name,
                    "distance_A": distance,
                })
        polar_rows.extend(polar)
        result = {
            "label": label,
            "antibody_chains": sorted(antibody_chains),
            "receptor_chains": sorted(receptor_chains),
            "atom_pairs_within_4.5A": len(pairs),
            "atom_pairs_within_3.5A": len(close),
            "antibody_interface_residues": len(antibody_residues),
            "receptor_interface_residues": len(receptor_residues),
            "antibody_residues_within_3.5A": len(antibody_close),
            "receptor_residues_within_3.5A": len(receptor_close),
            "contacts_by_chain_pair": dict(by_chain),
            "antibody_interface_residue_list": sorted(antibody_residues),
            "receptor_interface_residue_list": sorted(receptor_residues),
        }
        results["complexes"].append(result)
        for chain_pair, count in by_chain.items():
            interface_rows.append({"complex": label, "chain_pair": chain_pair, "atom_pairs_4.5A": count})
        print(label, json.dumps({k: v for k, v in result.items() if not k.endswith("list")}, indent=2))
        print(" receptor interface:", ", ".join(sorted(receptor_residues)))

    pd.DataFrame(interface_rows).to_csv(OUT / "erenumab_receptor_contacts.csv", index=False)
    pd.DataFrame(polar_rows).to_csv(OUT / "erenumab_receptor_polar_contacts.csv", index=False)

    for target_pdb, target_receptor_chain, target_ramp_chain, peptide_chain in [
        ("7KNU", "R", "E", "P"),
        ("6E3Y", "R", "E", "P"),
    ]:
        target_structure = PARSER.get_structure(target_pdb, str(REF / f"{target_pdb}.pdb"))
        target_model = target_structure[0]
        keys, fixed, moving, same_names = common_ca(model, "C", target_model, target_receptor_chain)
        superimposer = SVDSuperimposer()
        superimposer.set(fixed, moving)
        superimposer.run()
        rotation, translation = superimposer.get_rotran()
        rms = float(superimposer.get_rms())
        peptide_atoms = transform_atoms(target_model, {peptide_chain}, rotation, translation)
        antibody_atoms = protein_atoms(model, {"H", "L"})
        coords = np.array([atom.coord for atom in antibody_atoms])
        distances = []
        clashes = []
        for chain_id, residue, atom, xyz in peptide_atoms:
            delta = coords - xyz
            nearest_index = int(np.argmin(np.sum(delta * delta, axis=1)))
            nearest_distance = float(np.linalg.norm(delta[nearest_index]))
            distances.append(nearest_distance)
            if nearest_distance <= 3.5:
                nearest_atom = antibody_atoms[nearest_index]
                clashes.append({
                    "target": target_pdb,
                    "peptide_chain": chain_id,
                    "peptide_residue": residue_key(residue),
                    "peptide_atom": atom.name,
                    "antibody_residue": residue_key(nearest_atom.parent),
                    "antibody_atom": nearest_atom.name,
                    "distance_A": nearest_distance,
                })
        receptor_peptide_pairs = contact_pairs(target_model, {target_receptor_chain, target_ramp_chain}, {peptide_chain}, 4.5)
        receptor_peptide_residues = {residue_key(atom.parent) for atom, _, _ in receptor_peptide_pairs}
        antibody_receptor_residues = set(results["complexes"][0]["receptor_interface_residue_list"])
        mapped_peptide_epitope = set()
        for item in receptor_peptide_residues:
            chain_id, residue_label = item.split(":", 1)
            if chain_id == target_receptor_chain:
                mapped_peptide_epitope.add(f"C:{residue_label}")
            elif chain_id == target_ramp_chain:
                mapped_peptide_epitope.add(f"R:{residue_label}")
            else:
                mapped_peptide_epitope.add(item)
        overlap = sorted(mapped_peptide_epitope & antibody_receptor_residues)
        clash_df = pd.DataFrame(clashes)
        if not clash_df.empty:
            clash_df.to_csv(OUT / f"cgrp_erenumab_clashes_{target_pdb}.csv", index=False)
        summary = {
            "target": target_pdb,
            "receptor_ca_common_residues": len(keys),
            "receptor_ca_same_resname": same_names,
            "superposition_rmsd_A": rms,
            "peptide_atoms_tested": len(peptide_atoms),
            "peptide_atoms_with_antibody_atom_within_3.5A": len(clashes),
            "minimum_peptide_antibody_distance_A": min(distances) if distances else None,
            "peptide_residues_with_atom_within_3.5A": sorted({row["peptide_residue"] for row in clashes}),
            "receptor_peptide_interface_residues": sorted(receptor_peptide_residues),
            "antibody_and_cgrp_receptor_epitope_overlap_after_number_mapping": overlap,
        }
        results["cgrp_overlaps"].append(summary)
        print("\nCGRP overlap", json.dumps(summary, indent=2))

    (OUT / "structural_analysis.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
