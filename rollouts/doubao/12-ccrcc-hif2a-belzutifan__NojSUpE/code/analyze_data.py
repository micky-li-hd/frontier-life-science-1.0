import json
import math
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from openpyxl import load_workbook

ROOT = Path("/app")
RAW = ROOT / "analysis" / "raw"
OUT = ROOT / "analysis" / "out"
OUT.mkdir(parents=True, exist_ok=True)
THREE_TO_ONE = {key.upper(): value for key, value in protein_letters_3to1.items()}


def summarize(values):
    values = [float(value) for value in values]
    return {
        "n": len(values),
        "mean": float(np.mean(values)),
        "sd": float(np.std(values, ddof=1)) if len(values) > 1 else None,
        "values": values,
    }


def group(ws, row, first_col, label):
    cells = [ws.cell(row, first_col + offset).coordinate for offset in range(3)]
    stats = summarize([ws.cell(row, first_col + offset).value for offset in range(3)])
    stats["label"] = label
    stats["range"] = f"{cells[0]}:{cells[-1]}"
    return stats


def number(value):
    return f"{value:.6g}"


def analyze_workbook():
    workbook = load_workbook(RAW / "JCI201639.sdval.xlsx", data_only=True)
    lines = []
    results = {}

    ws = workbook["Figure 1"]
    control_ev = group(ws, 8, 2, "786-O EV sgCtrl")
    control_hif = group(ws, 8, 5, "786-O HIF-2A WT sgCtrl")
    rows = []
    for row, perturbation in [(9, "THOC2 sg1"), (10, "THOC2 sg2"), (11, "ALYREF sg1"), (12, "ALYREF sg2")]:
        ev = group(ws, row, 2, f"EV {perturbation}")
        hif = group(ws, row, 5, f"HIF-2A WT {perturbation}")
        ev_norm = ev["mean"] / control_ev["mean"]
        hif_norm = hif["mean"] / control_hif["mean"]
        rescue = (hif_norm - ev_norm) / (1 - ev_norm)
        item = {
            "perturbation": perturbation,
            "ev": ev,
            "hif2a": hif,
            "ev_normalized": ev_norm,
            "hif2a_normalized": hif_norm,
            "normalized_ratio": hif_norm / ev_norm,
            "rescue_fraction_of_deficit": rescue,
        }
        rows.append(item)
        lines.append(
            "Figure1L "
            f"{perturbation}: EV {ev['range']} mean={number(ev['mean'])}; "
            f"HIF2A {hif['range']} mean={number(hif['mean'])}; "
            f"normalized EV={number(ev_norm)}, HIF2A={number(hif_norm)}; "
            f"HIF2A/EV={number(item['normalized_ratio'])}; "
            f"rescue_fraction={number(rescue)}"
        )
    results["figure_1l_786o"] = {
        "control_ev": control_ev,
        "control_hif2a": control_hif,
        "comparisons": rows,
    }

    ws = workbook["Figure 3"]
    rows = []
    for row, block in [(11, "Figure3H"), (15, "Figure3I"), (19, "Figure3J")]:
        ev = group(ws, row, 2, "EV")
        socs3 = group(ws, row, 5, "SOCS3")
        gfp = group(ws, row, 8, "SOCS3+GFP")
        hif = group(ws, row, 11, "SOCS3+HIF-2A")
        rescue = (hif["mean"] - gfp["mean"]) / (ev["mean"] - gfp["mean"])
        item = {
            "block": block,
            "model_label_in_workbook": None,
            "ev": ev,
            "socs3": socs3,
            "gfp": gfp,
            "hif2a": hif,
            "hif2a_gfp_ratio": hif["mean"] / gfp["mean"],
            "rescue_fraction_of_ev_gfp_difference": rescue,
        }
        rows.append(item)
        lines.append(
            f"{block} model=UNLABELED: EV mean={number(ev['mean'])} ({ev['range']}); "
            f"SOCS3 mean={number(socs3['mean'])} ({socs3['range']}); "
            f"GFP mean={number(gfp['mean'])} ({gfp['range']}); "
            f"HIF2A mean={number(hif['mean'])} ({hif['range']}); "
            f"HIF2A/GFP={number(item['hif2a_gfp_ratio'])}; "
            f"rescue_fraction={number(rescue)}"
        )
    results["figure_3hij_unlabeled"] = rows

    ws = workbook["FIgure 6"]
    rows = []
    for first_col, guide in [(5, "sg3"), (8, "sg5"), (11, "sg8"), (14, "sg9")]:
        gfp = group(ws, 11, first_col, f"SOCS3+GFP {guide}")
        hif = group(ws, 12, first_col, f"SOCS3+HIF-2A {guide}")
        item = {
            "guide": guide,
            "guide_target_in_workbook": None,
            "model_label_in_workbook": None,
            "gfp": gfp,
            "hif2a": hif,
            "hif2a_gfp_ratio": hif["mean"] / gfp["mean"],
        }
        rows.append(item)
        lines.append(
            f"Figure6I {guide} target=UNLABELED model=UNLABELED: "
            f"GFP mean={number(gfp['mean'])} ({gfp['range']}); "
            f"HIF2A mean={number(hif['mean'])} ({hif['range']}); "
            f"HIF2A/GFP={number(item['hif2a_gfp_ratio'])}"
        )
    results["figure_6i_unlabeled"] = rows

    ws = workbook["Supplement Figure 4"]
    control = group(ws, 20, 2, "Ctrl")
    ruxo2 = group(ws, 20, 5, "Ruxo 2 uM")
    ruxo5 = group(ws, 20, 8, "Ruxo 5 uM")
    pt2977 = group(ws, 20, 11, "PT2977 2 uM")
    results["supplement_4n_unlabeled"] = {
        "model_label_in_workbook": None,
        "assay_label_in_workbook": None,
        "control": control,
        "ruxo2": ruxo2,
        "ruxo5": ruxo5,
        "pt2977_2um": pt2977,
        "pt2977_control_ratio": pt2977["mean"] / control["mean"],
    }
    lines.append(
        "Supplement4N model=UNLABELED assay=UNLABELED: "
        f"Ctrl mean={number(control['mean'])} ({control['range']}); "
        f"PT2977_2uM mean={number(pt2977['mean'])} ({pt2977['range']}); "
        f"PT2977/Ctrl={number(pt2977['mean'] / control['mean'])}"
    )

    ws = workbook["Supplement Figure 2"]
    expression = []
    for model, row in [("786-O", 55), ("786-O", 56), ("786-O", 57), ("A498", 60), ("A498", 61), ("A498", 62)]:
        gene = ws.cell(row, 2).value
        control = group(ws, row, 3, "sgCtrl")
        sg1 = group(ws, row, 6, "SOCS3 sg1")
        sg2 = group(ws, row, 9, "SOCS3 sg2")
        item = {
            "model": model,
            "gene": gene,
            "control": control,
            "socs3_sg1": sg1,
            "socs3_sg2": sg2,
            "sg1_control_ratio": sg1["mean"] / control["mean"],
            "sg2_control_ratio": sg2["mean"] / control["mean"],
        }
        expression.append(item)
        lines.append(
            f"Supplement2L {model} {gene}: Ctrl mean={number(control['mean'])}; "
            f"SOCS3sg1 mean={number(sg1['mean'])} ratio={number(item['sg1_control_ratio'])}; "
            f"SOCS3sg2 mean={number(sg2['mean'])} ratio={number(item['sg2_control_ratio'])}"
        )
    results["supplement_2l_expression"] = expression

    ws = workbook["Figure 1"]
    upstream = []
    for row, model in [(3, "786-O"), (4, "A498"), (5, "HKC8")]:
        control = group(ws, row, 2, "sgCtrl")
        for first_col, perturbation in [(5, "THOC2 sg1"), (8, "THOC2 sg2"), (11, "ALYREF sg1"), (14, "ALYREF sg2")]:
            treated = group(ws, row, first_col, perturbation)
            item = {
                "model": model,
                "perturbation": perturbation,
                "control_mean": control["mean"],
                "treated_mean": treated["mean"],
                "treated_control_ratio": treated["mean"] / control["mean"],
                "treated_range": treated["range"],
            }
            upstream.append(item)
            lines.append(
                f"Figure1J {model} {perturbation}: mean={number(treated['mean'])} "
                f"({treated['range']}); treated/Ctrl={number(item['treated_control_ratio'])}"
            )
    results["figure_1j_upstream"] = upstream

    (OUT / "workbook_effects.json").write_text(json.dumps(results, indent=2) + "\n")
    (OUT / "workbook_results.txt").write_text("\n".join(lines) + "\n")
    return lines


def residue_map(human, mouse):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(human, mouse)[0]
    human_blocks, mouse_blocks = alignment.aligned
    mapping = {}
    for (human_start, human_end), (mouse_start, mouse_end) in zip(human_blocks, mouse_blocks):
        for offset in range(human_end - human_start):
            mapping[int(mouse_start + offset + 1)] = int(human_start + offset + 1)
    return mapping, alignment.score


def ligand_contacts(structure_path, chain_id, ligand_name):
    structure = PDBParser(QUIET=True).get_structure("structure", structure_path)
    model = structure[0]
    ligand = next(residue for residue in model[chain_id] if residue.get_resname() == ligand_name)
    ligand_atoms = [atom for atom in ligand.get_atoms() if atom.element != "H"]
    contacts = {}
    for residue in model[chain_id]:
        if not is_aa(residue, standard=True):
            continue
        best = None
        for protein_atom in residue.get_atoms():
            if protein_atom.element == "H":
                continue
            for ligand_atom in ligand_atoms:
                distance = float(math.dist(protein_atom.coord, ligand_atom.coord))
                if best is None or distance < best[0]:
                    best = (distance, protein_atom.name, ligand_atom.name)
        if best[0] <= 5.0:
            key = "mouse_resname" if structure_path.stem == "7W80" else "resname"
            contacts[residue.id[1]] = {
                key: residue.resname,
                "distance_A": best[0],
                "protein_atom": best[1],
                "ligand_atom": best[2],
            }
    return ligand, ligand_atoms, contacts


def analyze_structures():
    human = str(SeqIO.read(RAW / "Q99814.fasta", "fasta").seq)
    mouse = str(SeqIO.read(RAW / "P97481.fasta", "fasta").seq)
    mapping, alignment_score = residue_map(human, mouse)
    ligand, ligand_atoms, contacts = ligand_contacts(RAW / "7W80.pdb", "B", "72Q")
    structure = PDBParser(QUIET=True).get_structure("7W80_check", RAW / "7W80.pdb")[0]
    mismatches = []
    modeled = 0
    for residue in structure["B"]:
        if not is_aa(residue, standard=True):
            continue
        number_ = residue.id[1]
        if 3 <= number_ <= 361:
            modeled += 1
            expected = mouse[number_ - 1]
            observed = THREE_TO_ONE[residue.resname]
            if expected != observed:
                mismatches.append({"resnum": number_, "observed": observed, "reference": expected})
    region_positions = [number_ for number_ in range(3, 362) if number_ in mapping]
    region_identical = sum(mouse[number_ - 1] == human[mapping[number_] - 1] for number_ in region_positions)
    contact_rows = []
    for number_ in sorted(contacts):
        contact = contacts[number_]
        human_number = mapping.get(number_)
        human_aa = human[human_number - 1] if human_number else None
        mouse_aa = mouse[number_ - 1]
        row = {
            "mouse_resnum": number_,
            "mouse_resname": contact["mouse_resname"],
            "distance_A": contact["distance_A"],
            "protein_atom": contact["protein_atom"],
            "ligand_atom": contact["ligand_atom"],
            "human_resnum": human_number,
            "human_resname": human_aa,
            "same_residue": human_aa == mouse_aa,
        }
        contact_rows.append(row)
    tsv_lines = [
        "mouse_resnum\tmouse_resname\tdistance_A\tprotein_atom\tligand_atom\thuman_resnum\thuman_resname\tsame_residue"
    ]
    for row in contact_rows:
        tsv_lines.append(
            f"{row['mouse_resnum']}\t{row['mouse_resname']}\t{row['distance_A']:.4f}\t"
            f"{row['protein_atom']}\t{row['ligand_atom']}\t{row['human_resnum']}\t"
            f"{row['human_resname']}\t{row['same_residue']}"
        )
    (OUT / "7w80_contacts.tsv").write_text("\n".join(tsv_lines) + "\n")

    entry = json.loads((OUT / "7W80_entry.json").read_text())
    search = json.loads((OUT / "pdb_search_72q_results.json").read_text())
    text_search = json.loads((OUT / "pdb_search_belzutifan.json").read_text())
    binding_search = json.loads((OUT / "pdb_search_binding_72q_results.json").read_text())
    _, _, human_5tbm_contacts = ligand_contacts(RAW / "human_pdb_headers" / "5TBM.pdb", "A", "79A")
    shared = sorted(set(contacts) & set(human_5tbm_contacts))
    summary = {
        "human_uniprot": "Q99814",
        "mouse_uniprot": "P97481",
        "alignment_score": alignment_score,
        "mouse_reference_region": "3-361",
        "region_aligned_positions": len(region_positions),
        "region_identical_positions": region_identical,
        "modeled_mouse_residues_checked": modeled,
        "modeled_mouse_reference_mismatches": mismatches,
        "pdb_7w80_resolution_A": entry["rcsb_entry_info"]["resolution_combined"][0],
        "ligand": "72Q",
        "ligand_heavy_atoms": len(ligand_atoms),
        "ligand_auth_chain": "B",
        "ligand_auth_resnum": ligand.id[1],
        "contacts_within_5A": len(contact_rows),
        "contacts_within_4A": sum(row["distance_A"] <= 4.0 for row in contact_rows),
        "contact_residues_identical_in_human": sum(row["same_residue"] for row in contact_rows),
        "closest_contact": min(contact_rows, key=lambda row: row["distance_A"]),
        "pdb_72q_search_total": search["total_count"],
        "pdb_72q_search_entries": [item["identifier"] for item in search["result_set"]],
        "pdb_belzutifan_fulltext_total": text_search["total_count"],
        "pdb_belzutifan_fulltext_entries": [item["identifier"] for item in text_search["result_set"]],
        "pdb_72q_binding_affinity_search_total": binding_search["total_count"],
        "human_5tbm": {
            "uniprot": "Q99814",
            "ligand": "79A",
            "resolution_A": 1.85,
            "contacts_within_5A": len(human_5tbm_contacts),
            "residue_numbers_shared_with_7w80": shared,
        },
    }
    (OUT / "structural_analysis.json").write_text(json.dumps(summary, indent=2) + "\n")
    lines = [
        "STRUCTURE 7W80",
        f"resolution_A={summary['pdb_7w80_resolution_A']}; ligand=72Q; heavy_atoms={len(ligand_atoms)}; auth=B:401",
        f"PDB 72Q search total={search['total_count']} entries={summary['pdb_72q_search_entries']}",
        f"PDB belzutifan full-text total={text_search['total_count']} entries={summary['pdb_belzutifan_fulltext_entries']}",
        f"PDB binding-affinity 72Q search total={binding_search['total_count']}",
        f"mouse P97481 modeled residues checked={modeled}; mismatches_vs_reference={len(mismatches)}",
        f"mouse 3-361 aligned positions={len(region_positions)}; identical_to_human_Q99814={region_identical}",
        f"72Q contacts <=5A={len(contact_rows)}; <=4A={summary['contacts_within_4A']}; "
        f"identical_in_human={summary['contact_residues_identical_in_human']}",
        "closest=" + json.dumps(summary["closest_contact"], sort_keys=True),
        "contact mapping (mouse:distance:human):",
    ]
    for row in contact_rows:
        lines.append(
            f"{row['mouse_resname']}{row['mouse_resnum']}:{row['distance_A']:.3f}A:"
            f"{row['protein_atom']}-{row['ligand_atom']} -> "
            f"human {row['human_resname']}{row['human_resnum']} same={row['same_residue']}"
        )
    lines.append(
        f"5TBM human Q99814 PT2385 79A contacts<=5A={len(human_5tbm_contacts)}; "
        f"shared residue numbers with 7W80={len(shared)}"
    )
    return lines


if __name__ == "__main__":
    workbook_lines = analyze_workbook()
    structure_lines = analyze_structures()
    all_lines = workbook_lines + [""] + structure_lines
    print("\n".join(all_lines))
    (OUT / "all_computed_results.txt").write_text("\n".join(all_lines) + "\n")
