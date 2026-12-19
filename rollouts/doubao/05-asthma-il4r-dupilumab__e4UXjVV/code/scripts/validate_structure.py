import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, Superimposer
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")
ROOT = Path("/app/analysis/data/structures")
OUT = Path("/app/analysis/results")
AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
parser = PDBParser(QUIET=True)


def residues(chain):
    return [r for r in chain if r.id[0] == " " and r.resname in AA3]


def atoms(residue_list):
    return [a for r in residue_list for a in r.get_atoms()
            if a.element not in ("H", "D") and a.coord is not None]


def dbref_map(pdb):
    for line in (ROOT / f"{pdb}.pdb").read_text().splitlines():
        if not line.startswith("DBREF") or line[12] != "C" and pdb == "6WGL":
            continue
        if not line.startswith("DBREF"):
            continue
        chain = line[12]
        acc = line[33:41].strip()
        try:
            pstart, pend = int(line[14:18]), int(line[20:24])
            ustart = int(line[55:60])
        except ValueError:
            continue
        if acc == "P24394":
            return {"chain": chain, "pstart": pstart, "pend": pend, "ustart": ustart}
    raise ValueError(f"No P24394 DBREF for {pdb}")


def uniprot(residue, ref):
    n = residue.id[1]
    if ref["pstart"] <= n <= ref["pend"]:
        return str(ref["ustart"] + n - ref["pstart"])
    return None


def contact_residues(receptor, partner, ref, cutoff):
    partner_atoms = atoms(residues(partner))
    tree = cKDTree(np.array([a.coord for a in partner_atoms]))
    result = {}
    for residue in residues(receptor):
        uid = uniprot(residue, ref)
        if uid is None:
            continue
        residue_atoms = atoms([residue])
        if not residue_atoms:
            continue
        distances, _ = tree.query(np.array([a.coord for a in residue_atoms]), k=1)
        minimum = float(np.min(distances))
        if minimum <= cutoff:
            result[uid] = minimum
    return result


def ligand_epitope_residues(receptor, ligand, cutoff=4.5):
    receptor_atoms = atoms(residues(receptor))
    tree = cKDTree(np.array([a.coord for a in receptor_atoms]))
    result = []
    for residue in residues(ligand):
        residue_atoms = atoms([residue])
        if not residue_atoms:
            continue
        distances, _ = tree.query(np.array([a.coord for a in residue_atoms]), k=1)
        if float(np.min(distances)) <= cutoff:
            result.append(residue)
    return result


specs = {
    "dupilumab": ("6WGL", ["A", "B"]),
    "IL4": ("1IAR", ["A"]),
    "IL13": ("3BPO", ["A"]),
}
structures = {}
refs = {}
contact_sets = {}
rows = []
for label, (pdb, partner_chains) in specs.items():
    model = parser.get_structure(pdb, ROOT / f"{pdb}.pdb")[0]
    structures[label] = model
    ref = dbref_map(pdb)
    refs[label] = ref
    receptor = model[ref["chain"]]
    for cutoff in [3.5, 4.0, 4.5, 5.0]:
        combined = {}
        for chain_id in partner_chains:
            one = contact_residues(receptor, model[chain_id], ref, cutoff)
            for uid, distance in one.items():
                combined[uid] = min(distance, combined.get(uid, np.inf))
        contact_sets[(label, cutoff)] = set(combined)
        rows.append({"interface": label, "pdb": pdb, "cutoff_A": cutoff,
                     "n_receptor_contacts": len(combined),
                     "residues": ";".join(sorted(combined, key=int))})

overlap_rows = []
for cutoff in [3.5, 4.0, 4.5, 5.0]:
    dup = contact_sets[("dupilumab", cutoff)]
    il4 = contact_sets[("IL4", cutoff)]
    il13 = contact_sets[("IL13", cutoff)]
    shared = il4 & il13
    for comparison, other in [("IL4", il4), ("IL13", il13), ("IL4_IL13_shared", shared)]:
        overlap = dup & other
        overlap_rows.append({
            "cutoff_A": cutoff, "comparison": comparison,
            "n_dupilumab": len(dup), "n_other": len(other),
            "n_overlap": len(overlap),
            "fraction_other_overlapped": len(overlap) / len(other) if other else np.nan,
            "overlap_residues": ";".join(sorted(overlap, key=int)),
        })

# D1 superposition and ligand-side epitope occlusion after moving only Fab.
dup_model = structures["dupilumab"]
dup_ref = refs["dupilumab"]
dup_receptor = dup_model[dup_ref["chain"]]
dup_by_uid = {uniprot(r, dup_ref): r for r in residues(dup_receptor)}
occlusion_rows = []
for label in ["IL4", "IL13"]:
    target_model = structures[label]
    target_ref = refs[label]
    target_receptor = target_model[target_ref["chain"]]
    target_by_uid = {uniprot(r, target_ref): r for r in residues(target_receptor)}
    moving_ca, fixed_ca = [], []
    for uid, moving_residue in dup_by_uid.items():
        if uid is None or not (26 <= int(uid) <= 120) or uid not in target_by_uid:
            continue
        moving_atom = next((a for a in moving_residue if a.name == "CA"), None)
        fixed_atom = next((a for a in target_by_uid[uid] if a.name == "CA"), None)
        if moving_atom is not None and fixed_atom is not None:
            moving_ca.append(moving_atom)
            fixed_ca.append(fixed_atom)
    superposition = Superimposer()
    superposition.set_atoms(fixed_ca, moving_ca)
    rotation, translation = superposition.rotran
    fab_atoms = []
    for chain_id in ["A", "B"]:
        fab_atoms.extend(atoms(residues(dup_model[chain_id])))
    fab_xyz = np.array([a.coord for a in fab_atoms]) @ rotation + translation
    fab_tree = cKDTree(fab_xyz)
    ligand_chain = "A"
    epitope = ligand_epitope_residues(target_receptor, target_model[ligand_chain], 4.5)
    counts = {2.5: 0, 3.0: 0, 4.5: 0}
    minima = []
    for residue in epitope:
        xyz = np.array([a.coord for a in atoms([residue])])
        distances, _ = fab_tree.query(xyz, k=1)
        minimum = float(np.min(distances))
        minima.append(minimum)
        for cutoff in counts:
            if minimum <= cutoff:
                counts[cutoff] += 1
    occlusion_rows.append({
        "ligand": label, "pdb": specs[label][0], "aligned_D1_CA": len(fixed_ca),
        "D1_RMSD_A": superposition.rms,
        "ligand_receptor_contact_residues": len(epitope),
        "epitope_residues_with_Fab_within_2.5A": counts[2.5],
        "epitope_residues_with_Fab_within_3.0A": counts[3.0],
        "epitope_residues_with_Fab_within_4.5A": counts[4.5],
        "median_min_Fab_ligand_epitope_distance_A": float(np.median(minima)),
    })

pd.DataFrame(rows).to_csv(OUT / "structure_cutoff_sensitivity.tsv", sep="\t", index=False)
pd.DataFrame(overlap_rows).to_csv(OUT / "structure_overlap_cutoff_sensitivity.tsv", sep="\t", index=False)
pd.DataFrame(occlusion_rows).to_csv(OUT / "structure_ligand_epitope_occlusion.tsv", sep="\t", index=False)
print("CUTOFF SENSITIVITY")
print(pd.DataFrame(rows)[["interface", "cutoff_A", "n_receptor_contacts"]].to_string(index=False))
print("\nOVERLAP")
print(pd.DataFrame(overlap_rows).to_string(index=False))
print("\nOCCLUSION")
print(pd.DataFrame(occlusion_rows).to_string(index=False))
