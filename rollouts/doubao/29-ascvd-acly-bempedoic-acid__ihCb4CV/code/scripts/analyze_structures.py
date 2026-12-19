#!/usr/bin/env python3
import concurrent.futures
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.spatial.distance import cdist


ROOT = Path("/app")
STRUCT = ROOT / "data/raw/structures"
COMP_DIR = STRUCT / "components"
PDB_DIR = STRUCT / "pdb"
OUT = ROOT / "analysis/tables"
LOG = ROOT / "analysis/logs/structure_engagement.log"
TARGET_KEYS = {
    "bempedoic_acid": "HYHMLYSLQUKXKP-UHFFFAOYSA-N",
    "bempedoic_acid_coa": "UZSFCPYYQIPLMV-QGGHQSAPSA-N",
    "esp15228": "NHVXRVOYVVPVDU-UHFFFAOYSA-N",
}
DOWNLOAD_PDBS = {
    "6HXM": ["FLC", "COA"],
    "6Z2H": ["Q5B", "ACO", "OAA"],
    "6O0H": ["LBG"],
    "9R90": ["W1K"],
}


def get_json(url, path, attempts=8):
    if path.exists() and path.stat().st_size > 50:
        return json.loads(path.read_text())
    last = None
    for attempt in range(attempts):
        try:
            response = requests.get(url, timeout=180)
            if response.ok and response.text.startswith("{"):
                data = response.json()
                path.write_text(json.dumps(data))
                return data
            last = f"HTTP {response.status_code}: {response.text[:160]}"
        except Exception as exc:
            last = repr(exc)
        time.sleep(1 + attempt)
    raise RuntimeError(f"{url}: {last}")


def download_pdb(pdb_id):
    path = PDB_DIR / f"{pdb_id}.pdb"
    if path.exists() and path.stat().st_size > 1000:
        return path
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    last = None
    for attempt in range(8):
        try:
            response = requests.get(url, timeout=300)
            if response.ok and response.text.startswith(("HEADER", "ATOM", "REMARK")):
                path.write_text(response.text)
                return path
            last = f"HTTP {response.status_code}"
        except Exception as exc:
            last = repr(exc)
        time.sleep(1 + attempt)
    raise RuntimeError(f"{url}: {last}")


def parse_pdb(path):
    proteins = []
    ligands = {}
    model = 0
    for line in path.read_text().splitlines():
        if line.startswith("MODEL"):
            model += 1
            if model > 1:
                break
        if line.startswith("ENDMDL") and model == 1:
            break
        if line.startswith(("ATOM  ", "HETATM")):
            altloc = line[16:17]
            if altloc not in {" ", "A"}:
                continue
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            atom_name = line[12:16].strip()
            if element == "H" or (not element and atom_name.startswith("H")):
                continue
            try:
                xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            except ValueError:
                continue
            resname = line[17:20].strip()
            chain = line[21:22].strip()
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            icode = line[26:27].strip()
            atom = {
                "xyz": xyz, "chain": chain, "resseq": resseq, "icode": icode,
                "resname": resname, "atom": atom_name,
            }
            if line.startswith("ATOM  "):
                proteins.append(atom)
            elif resname in {"FLC", "COA", "Q5B", "ACO", "OAA", "LBG", "W1K", "A1JTY"}:
                key = (resname, chain, resseq, icode)
                ligands.setdefault(key, []).append(atom)
    return proteins, ligands


def ligand_contacts(pdb_id, ligand_key, ligand_atoms, protein_atoms):
    if not protein_atoms or not ligand_atoms:
        return []
    protein_xyz = np.vstack([a["xyz"] for a in protein_atoms])
    ligand_xyz = np.vstack([a["xyz"] for a in ligand_atoms])
    distances = cdist(ligand_xyz, protein_xyz)
    residue_min = {}
    residue_pairs = {}
    for lig_idx, prot_idx in np.argwhere(distances <= 5.0):
        prot = protein_atoms[prot_idx]
        key = (prot["chain"], prot["resseq"], prot["icode"], prot["resname"])
        distance = distances[lig_idx, prot_idx]
        residue_min[key] = min(residue_min.get(key, np.inf), float(distance))
        if distance <= 4.5:
            residue_pairs[key] = residue_pairs.get(key, 0) + 1
    rows = []
    for key, minimum in sorted(residue_min.items(), key=lambda item: (item[0][0], item[0][1], item[0][2])):
        chain, resseq, icode, resname = key
        rows.append({
            "pdb_id": pdb_id,
            "ligand_resname": ligand_key[0],
            "ligand_chain": ligand_key[1],
            "ligand_resseq": ligand_key[2],
            "ligand_icode": ligand_key[3],
            "protein_chain": chain,
            "protein_resseq": resseq,
            "protein_icode": icode,
            "protein_resname": resname,
            "min_distance_A": minimum,
            "atom_pairs_le_4_5A": residue_pairs.get(key, 0),
            "contact_le_4_5A": key in residue_pairs,
        })
    return rows


def main():
    inventory = json.loads((STRUCT / "acly_all36_ligands.json").read_text())["data"]["entries"]
    entries = [x["rcsb_id"] for x in inventory]
    comp_ids = set()
    entry_components = {}
    for entry in inventory:
        comps = []
        for nonpolymer in entry.get("nonpolymer_entities") or []:
            comp_id = nonpolymer.get("pdbx_entity_nonpoly", {}).get("comp_id")
            if comp_id:
                comps.append(comp_id)
                comp_ids.add(comp_id)
        entry_components[entry["rcsb_id"]] = comps

    def fetch_comp(comp_id):
        url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}"
        return comp_id, get_json(url, COMP_DIR / f"{comp_id}.json")

    comp_data = {}
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(fetch_comp, comp_id) for comp_id in sorted(comp_ids)]
        for future in concurrent.futures.as_completed(futures):
            try:
                comp_id, data = future.result()
                comp_data[comp_id] = data
            except Exception as exc:
                failures.append(repr(exc))

    identity_rows = []
    for comp_id, data in sorted(comp_data.items()):
        chem = data.get("chem_comp", {})
        desc = data.get("rcsb_chem_comp_descriptor", {})
        key = desc.get("InChIKey", "")
        formula = chem.get("formula", "")
        name = chem.get("name", "")
        exact = [target for target, target_key in TARGET_KEYS.items() if key == target_key]
        connectivity = [target for target, target_key in TARGET_KEYS.items() if key and key.split("-")[0] == target_key.split("-")[0]]
        text_hit = any(term in name.lower() for term in ["bempedoic", "etc-1002", "etc1002", "esp-55016", "esp15228", "esp-15228"])
        identity_rows.append({
            "comp_id": comp_id,
            "name": name,
            "formula": formula,
            "InChIKey": key,
            "exact_target_match": ";".join(exact),
            "connectivity_target_match": ";".join(connectivity),
            "bempedoic_text_hit": text_hit,
            "entries": ";".join(entry for entry, comps in entry_components.items() if comp_id in comps),
        })
    identities = pd.DataFrame(identity_rows)
    identities.to_csv(OUT / "rcsb_acly_component_identity_screen.tsv", sep="\t", index=False)
    hits = identities[(identities.exact_target_match != "") | (identities.connectivity_target_match != "") | identities.bempedoic_text_hit]

    contact_rows = []
    for pdb_id, ligands in DOWNLOAD_PDBS.items():
        path = download_pdb(pdb_id)
        proteins, parsed_ligands = parse_pdb(path)
        for ligand_key, atoms in parsed_ligands.items():
            if ligand_key[0] not in ligands:
                continue
            contact_rows.extend(ligand_contacts(pdb_id, ligand_key, atoms, proteins))
    contacts = pd.DataFrame(contact_rows)
    contacts.to_csv(OUT / "structure_ligand_contacts.tsv", sep="\t", index=False)

    lines = [
        f"Human ACLY P53396 RCSB search entries: {len(entries)}",
        f"Unique nonpolymer component IDs: {len(comp_ids)}; descriptors fetched: {len(comp_data)}; failures: {len(failures)}",
        f"Exact/connectivity/name target hits across ACLY components: {len(hits)}",
    ]
    if len(hits):
        lines.append(hits.to_string(index=False))
    else:
        lines.append("No ACLY entry contained a component matching bempedoic acid, bempedoic acid-CoA, or ESP15228 by full InChIKey, connectivity block, or name.")
    lines.append("")
    lines.append("Selected measured ligand environments (protein residues within 4.5 A; minimum heavy-atom distance):")
    for pdb_id, ligands in DOWNLOAD_PDBS.items():
        subset = contacts[(contacts.pdb_id == pdb_id) & contacts.contact_le_4_5A] if len(contacts) else contacts
        lines.append(f"\n{pdb_id}: {len(subset)} contacting residue rows across all instances")
        for ligand in ligands:
            lig = subset[subset.ligand_resname == ligand] if len(subset) else subset
            if not len(lig):
                lines.append(f"  {ligand}: no parsed instance/contacts")
                continue
            residues = sorted(set(zip(lig.protein_chain, lig.protein_resseq, lig.protein_resname)))
            formatted = ", ".join(f"{chain}:{resname}{resseq}" for chain, resseq, resname in residues)
            lines.append(f"  {ligand}: {len(residues)} distinct chain/residue contacts: {formatted}")
            nearest = lig.nsmallest(12, "min_distance_A")
            lines.append("  nearest rows: " + "; ".join(
                f"{r.protein_chain}:{r.protein_resname}{r.protein_resseq}-{r.ligand_resname}={r.min_distance_A:.2f}A"
                for r in nearest.itertuples()
            ))
    if failures:
        lines.append("Failures: " + json.dumps(failures))
    global_search_path = STRUCT / "rcsb_global_A1JTY_search.json"
    if global_search_path.exists():
        global_search = json.loads(global_search_path.read_text())
        ids = [x["identifier"] for x in global_search.get("result_set", [])]
        lines.append(f"Global RCSB entry search for component A1JTY (bempedoic acid): total={global_search.get('total_count')} IDs={ids}")
        lines.append("9T5S is annotated as human PPARalpha/PGC-1alpha with bempedoic acid, not ACLY.")
    LOG.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
