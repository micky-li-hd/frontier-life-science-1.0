#!/usr/bin/env python3
"""Compare MYH7 motor/core, converter and lever coordinates after rigid fitting."""
import json
from pathlib import Path

import gemmi
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "analysis" / "tables"
HUMAN = "".join(line.strip() for line in (ROOT / "data/raw/P12883.fasta").read_text().splitlines()
                if not line.startswith(">"))
AA3 = gemmi.TabulatedResidueKind if False else None

def one_letter(name):
    try:
        return gemmi.find_tabulated_residue(name).one_letter_code.upper()
    except Exception:
        return "X"

def load_chain(pdb_id, chain_name="A"):
    st = gemmi.read_structure(str(RAW / f"{pdb_id}.cif.gz"))
    st.remove_alternative_conformations()
    model = st[0]
    chain = model[chain_name]
    ca = {}
    for res in chain:
        if not gemmi.find_tabulated_residue(res.name).is_amino_acid():
            continue
        for atom in res:
            if atom.name == "CA" and atom.element != gemmi.Element("H"):
                ca[res.seqid.num] = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                break
    matches = sum(one_letter(res.name) == HUMAN[res.seqid.num - 1]
                  for res in chain if res.seqid.num in range(1, len(HUMAN) + 1)
                  and gemmi.find_tabulated_residue(res.name).is_amino_acid())
    comparable = sum(1 for res in chain if res.seqid.num in range(1, len(HUMAN) + 1)
                     and gemmi.find_tabulated_residue(res.name).is_amino_acid())
    return ca, matches, comparable

def kabsch_rmsd(mobile, target):
    mobile_center = mobile.mean(axis=0)
    target_center = target.mean(axis=0)
    x = mobile - mobile_center
    y = target - target_center
    covariance = x.T @ y
    u, _, vt = np.linalg.svd(covariance)
    rotation = vt.T @ u.T
    if np.linalg.det(rotation) < 0:
        vt[-1, :] *= -1
        rotation = vt.T @ u.T
    fitted = x @ rotation
    return float(np.sqrt(np.mean(np.sum((fitted - y) ** 2, axis=1)))), fitted, rotation, target_center

def pair_metrics(drug_id, apo_id, drug_chain="A", apo_chain="A"):
    drug, dm, dn = load_chain(drug_id, drug_chain)
    apo, am, an = load_chain(apo_id, apo_chain)
    common = sorted(set(drug) & set(apo))
    core = [p for p in common if 85 <= p <= 650]
    mobile = np.array([drug[p] for p in core])
    target = np.array([apo[p] for p in core])
    core_rmsd, fitted_core, _, _ = kabsch_rmsd(mobile, target)
    # Apply the core-derived transform to every common CA.
    mc = mobile.mean(axis=0)
    tc = target.mean(axis=0)
    x = mobile - mc
    y = target - tc
    u, _, vt = np.linalg.svd(x.T @ y)
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt[-1, :] *= -1
        rot = vt.T @ u.T
    def fitted_point(point):
        return (point - mc) @ rot + tc
    segments = {
        "core_85_650": core,
        "relay_converter_651_778": [p for p in common if 651 <= p <= 778],
        "lever_779_840": [p for p in common if 779 <= p <= 840],
        "distal_841_932": [p for p in common if 841 <= p <= 932],
        "pocket_120_774_contact": [p for p in common if p in {120, 163, 164, 167, 168, 170, 497, 500, 666, 710, 711, 712, 713, 717, 721, 722, 770, 774}],
    }
    result = {"drug": drug_id, "apo": apo_id, "drug_chain": drug_chain, "apo_chain": apo_chain,
              "drug_human_matches": dm, "drug_comparable": dn,
              "apo_human_matches": am, "apo_comparable": an,
              "common_ca": len(common), "core_ca": len(core), "core_rmsd_A": core_rmsd}
    for name, positions in segments.items():
        if not positions or name == "core_85_650":
            continue
        displacements = []
        for p in positions:
            fp = fitted_point(drug[p])
            displacements.append(float(np.linalg.norm(fp - apo[p])))
        result[name + "_n"] = len(positions)
        result[name + "_rmsd_A"] = float(np.sqrt(np.mean(np.square(displacements))))
        result[name + "_median_displacement_A"] = float(np.median(displacements))
    for p in [712, 722, 770, 774, 800, 820, 840, 870, 900]:
        if p in common:
            result[f"displacement_{p}_A"] = float(np.linalg.norm(fitted_point(drug[p]) - apo[p]))
    return result

pairs = [
    ("9YOP", "9YRG", "A", "A"), ("9YOP", "9YRG", "B", "B"),
    ("9YP9", "9YR7", "A", "A"), ("9YP9", "9YR7", "B", "B"),
    ("9YP9", "9YOP", "A", "A"), ("9YP9", "9YOP", "B", "B"),
    ("9YR7", "9YOP", "A", "A"), ("9YR7", "9YOP", "B", "B"),
    ("9YP9", "9YRG", "A", "A"), ("9YP9", "9YRG", "B", "B"),
    ("9GZ2", "9HTF", "A", "A"), ("9GZ2", "9HTG", "A", "A"),
    ("9GZ1", "9YOP", "A", "A"), ("9GZ1", "9YOP", "B", "B"),
]
results = []
for pair in pairs:
    try:
        result = pair_metrics(*pair)
        results.append(result)
        print(json.dumps(result))
    except Exception as exc:
        print("FAILED", pair, type(exc).__name__, str(exc))
(OUT / "motor_conformation_comparisons.json").write_text(json.dumps(results, indent=2))
