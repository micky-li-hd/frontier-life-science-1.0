#!/usr/bin/env python3
"""Compute direct mitapivat-PKLR contacts and structural quality controls."""

import json
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio.Data.IUPACData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"
OUT.mkdir(exist_ok=True)

PDB_IDS = ["8XFD", "9WDO"]
CONTACT_CUTOFF = 4.5
POLAR_CUTOFF = 3.6

pubchem = json.load((RAW / "pubchem_mitapivat_identity.json").open())
pubchem_props = pubchem["PropertyTable"]["Properties"][0]
chemcomp = json.load((RAW / "rcsb_chemcomp_WV2.json").open())
chemcomp_key = chemcomp["rcsb_chem_comp_descriptor"]["InChIKey"]

uniprot = json.load((RAW / "uniprot_P30613.json").open())
uniprot_seq = uniprot["sequence"]["value"]
functional_sites = set()
for feature in uniprot.get("features", []):
    if feature["type"] in {"Active site", "Binding site", "Site"}:
        start = feature["location"]["start"]["value"]
        end = feature["location"]["end"]["value"]
        functional_sites.update(range(start, end + 1))


def sequence_scheme(cif_dict):
    prefix = "_pdbx_poly_seq_scheme."
    columns = ["seq_id", "mon_id", "auth_seq_num", "pdb_strand_id", "pdb_ins_code"]
    rows = zip(*[cif_dict[prefix + column] for column in columns])
    mapping = {}
    first_chain = None
    chain_a_scheme = []
    for seq_id, mon_id, auth_seq, chain, icode in rows:
        seq_id = int(seq_id)
        mapping[(chain, auth_seq, icode)] = seq_id
        if first_chain is None:
            first_chain = chain
        if chain == first_chain:
            chain_a_scheme.append((seq_id, mon_id))
    return mapping, chain_a_scheme


def uniProt_position(entity_seq, regions):
    for region in regions:
        begin = region["entity_beg_seq_id"]
        length = region["length"]
        ref_begin = region["ref_beg_seq_id"]
        if begin <= entity_seq < begin + length:
            return ref_begin + entity_seq - begin
    return None


def validation_for(pdb_id):
    path = RAW / f"{pdb_id}_validation.xml"
    root = ET.parse(path).getroot()
    entry = root if root.tag == "Entry" else root.find(".//Entry")
    ligands = []
    for node in root.iter("ModelledSubgroup"):
        if node.attrib.get("resname") == "WV2":
            ligands.append(dict(node.attrib))
    return {
        "resolution": entry.attrib.get("PDB-resolution") if entry is not None else None,
        "r_work": entry.attrib.get("PDB-R") if entry is not None else None,
        "r_free": entry.attrib.get("PDB-Rfree") if entry is not None else None,
        "wv2_validation": ligands,
    }


result = {
    "pubchem_cid": pubchem_props["CID"],
    "pubchem_inchikey": pubchem_props["InChIKey"],
    "pdb_ligand": "WV2",
    "pdb_inchikey": chemcomp_key,
    "inchikey_match": pubchem_props["InChIKey"] == chemcomp_key,
    "functional_site_positions_from_uniprot": sorted(functional_sites),
    "structures": {},
}
all_contacts_tsv = ["pdb\tligand_chain\tligand_resnum\tprotein_chain\tprotein_resname\tprotein_auth_seq\tuniprot_pos\tmin_distance_A\tnearest_protein_atom\tnearest_ligand_atom"]
polar_tsv = ["pdb\tligand_chain\tligand_resnum\tprotein_chain\tprotein_resname\tuniprot_pos\tprotein_atom\tligand_atom\tdistance_A"]

for pdb_id in PDB_IDS:
    cif_path = RAW / f"{pdb_id}.cif"
    cif_dict = MMCIF2Dict(cif_path)
    seq_map, chain_scheme = sequence_scheme(cif_dict)
    entity = json.load((RAW / f"rcsb_{pdb_id}_polymer1.json").open())
    regions = entity["rcsb_polymer_entity_align"][0]["aligned_regions"]
    entity_description = entity["rcsb_polymer_entity"]["pdbx_description"]

    comparisons = []
    for entity_seq, resname in chain_scheme:
        ref_pos = uniProt_position(entity_seq, regions)
        if ref_pos is None or not (1 <= ref_pos <= len(uniprot_seq)):
            continue
        expected = uniprot_seq[ref_pos - 1]
        observed = protein_letters_3to1_extended.get(resname.capitalize(), "?")
        comparisons.append((entity_seq, ref_pos, observed == expected))
    mismatches = [x for x in comparisons if not x[2]]

    structure = MMCIFParser(QUIET=True).get_structure(pdb_id, str(cif_path))
    model = next(structure.get_models())
    protein_residues = []
    fbpa = []
    for chain in model:
        for residue in chain:
            if residue.id[0] == " ":
                key = (chain.id, str(residue.id[1]), residue.id[2].strip() or ".")
                entity_seq = seq_map.get(key)
                ref_pos = uniProt_position(entity_seq, regions) if entity_seq is not None else None
                atoms = [atom for atom in residue.get_atoms() if atom.element != "H"]
                if atoms:
                    protein_residues.append({
                        "chain": chain.id,
                        "residue": residue,
                        "resname": residue.resname,
                        "auth_seq": residue.id[1],
                        "entity_seq": entity_seq,
                        "uniprot_pos": ref_pos,
                        "coords": np.asarray([atom.coord for atom in atoms]),
                        "atoms": atoms,
                    })
            elif residue.resname == "FBP":
                atoms = [atom for atom in residue.get_atoms() if atom.element != "H"]
                if atoms:
                    fbpa.append({"chain": chain.id, "resnum": residue.id[1],
                                 "coords": np.asarray([atom.coord for atom in atoms])})

    ligands_out = []
    union = defaultdict(lambda: {"observations": 0, "chains": set(), "min_distance": float("inf")})
    for chain in model:
        for ligand in chain:
            if ligand.id[0] != "H_WV2":
                continue
            ligand_atoms = [atom for atom in ligand.get_atoms() if atom.element != "H"]
            ligand_coords = np.asarray([atom.coord for atom in ligand_atoms])
            contacts = []
            polar_contacts = []
            for protein in protein_residues:
                distances = np.linalg.norm(
                    protein["coords"][:, None, :] - ligand_coords[None, :, :], axis=2
                )
                min_distance = float(distances.min())
                if min_distance <= CONTACT_CUTOFF:
                    p_index, l_index = np.unravel_index(distances.argmin(), distances.shape)
                    nearest_p = protein["atoms"][p_index]
                    nearest_l = ligand_atoms[l_index]
                    contact = {
                        "protein_chain": protein["chain"],
                        "protein_resname": protein["resname"],
                        "protein_auth_seq": protein["auth_seq"],
                        "uniprot_pos": protein["uniprot_pos"],
                        "min_distance_A": round(min_distance, 3),
                        "nearest_protein_atom": nearest_p.name,
                        "nearest_ligand_atom": nearest_l.name,
                    }
                    contacts.append(contact)
                    all_contacts_tsv.append(
                        f"{pdb_id}\t{chain.id}\t{ligand.id[1]}\t{protein['chain']}\t{protein['resname']}\t"
                        f"{protein['auth_seq']}\t{protein['uniprot_pos']}\t{min_distance:.3f}\t{nearest_p.name}\t{nearest_l.name}"
                    )
                    if protein["uniprot_pos"] is not None:
                        key = (protein["uniprot_pos"], protein["resname"])
                        union[key]["observations"] += 1
                        union[key]["chains"].add(protein["chain"])
                        union[key]["min_distance"] = min(union[key]["min_distance"], min_distance)

                # N/O-only polar proximity; no donor/acceptor assignment is made without hydrogens.
                p_polar_idx = [i for i, atom in enumerate(protein["atoms"]) if atom.element in {"N", "O"}]
                l_polar_idx = [i for i, atom in enumerate(ligand_atoms) if atom.element in {"N", "O"}]
                if p_polar_idx and l_polar_idx:
                    polar_dist = distances[np.ix_(p_polar_idx, l_polar_idx)]
                    for local_p, local_l in zip(*np.where(polar_dist <= POLAR_CUTOFF)):
                        pi = p_polar_idx[int(local_p)]
                        li = l_polar_idx[int(local_l)]
                        distance = float(polar_dist[int(local_p), int(local_l)])
                        polar_contacts.append({
                            "protein_chain": protein["chain"],
                            "protein_resname": protein["resname"],
                            "uniprot_pos": protein["uniprot_pos"],
                            "protein_atom": protein["atoms"][pi].name,
                            "ligand_atom": ligand_atoms[li].name,
                            "distance_A": round(distance, 3),
                        })
                        polar_tsv.append(
                            f"{pdb_id}\t{chain.id}\t{ligand.id[1]}\t{protein['chain']}\t{protein['resname']}\t"
                            f"{protein['uniprot_pos']}\t{protein['atoms'][pi].name}\t{ligand_atoms[li].name}\t{distance:.3f}"
                        )

            nearest_functional_site = None
            for protein in protein_residues:
                if protein["uniprot_pos"] not in functional_sites:
                    continue
                distance = float(np.linalg.norm(
                    protein["coords"][:, None, :] - ligand_coords[None, :, :], axis=2
                ).min())
                if nearest_functional_site is None or distance < nearest_functional_site["min_distance_A"]:
                    nearest_functional_site = {
                        "protein_chain": protein["chain"],
                        "resname": protein["resname"],
                        "uniprot_pos": protein["uniprot_pos"],
                        "min_distance_A": round(distance, 3),
                    }
            nearest_fbp = None
            for fbp in fbpa:
                distance = float(np.linalg.norm(
                    fbp["coords"][:, None, :] - ligand_coords[None, :, :], axis=2
                ).min())
                if nearest_fbp is None or distance < nearest_fbp["min_distance_A"]:
                    nearest_fbp = {"fbp_chain": fbp["chain"], "fbp_resnum": fbp["resnum"],
                                  "min_distance_A": round(distance, 3)}

            ligands_out.append({
                "ligand_chain": chain.id,
                "ligand_resnum": ligand.id[1],
                "n_contact_residue_instances": len(contacts),
                "contacts": sorted(contacts, key=lambda x: x["min_distance_A"]),
                "polar_contacts": sorted(polar_contacts, key=lambda x: x["distance_A"]),
                "nearest_annotated_functional_site": nearest_functional_site,
                "nearest_fbp": nearest_fbp,
            })

    union_out = []
    for (pos, resname), values in sorted(union.items()):
        union_out.append({
            "uniprot_pos": pos,
            "resname": resname,
            "observations": values["observations"],
            "protein_chains": sorted(values["chains"]),
            "min_distance_A": round(values["min_distance"], 3),
        })

    result["structures"][pdb_id] = {
        "description": entity_description,
        "sequence_region": regions,
        "sequence_positions_compared_to_P30613": len(comparisons),
        "sequence_mismatches": len(mismatches),
        "mismatch_examples": mismatches[:10],
        "n_wv2_ligands": len(ligands_out),
        "union_contact_residues_4_5A": union_out,
        "ligands": ligands_out,
        "validation": validation_for(pdb_id),
    }

with (OUT / "structure_summary.json").open("w") as handle:
    json.dump(result, handle, indent=2)
with (OUT / "structure_contacts.tsv").open("w") as handle:
    handle.write("\n".join(all_contacts_tsv) + "\n")
with (OUT / "structure_polar_contacts.tsv").open("w") as handle:
    handle.write("\n".join(polar_tsv) + "\n")

print("InChIKey match:", result["inchikey_match"])
for pdb_id, data in result["structures"].items():
    print(f"\n{pdb_id}: {data['description']}")
    print(f"sequence compared={data['sequence_positions_compared_to_P30613']} mismatches={data['sequence_mismatches']}")
    print(f"WV2 ligands={data['n_wv2_ligands']}; union residues={len(data['union_contact_residues_4_5A'])}")
    print("contacts:", ", ".join(f"{x['resname']}{x['uniprot_pos']}" for x in data["union_contact_residues_4_5A"]))
    print("validation:", json.dumps(data["validation"]))
    for ligand in data["ligands"]:
        print(f" ligand {ligand['ligand_chain']}/{ligand['ligand_resnum']}: "
              f"contact_instances={ligand['n_contact_residue_instances']}, "
              f"nearest_site={ligand['nearest_annotated_functional_site']}, nearest_FBP={ligand['nearest_fbp']}")
        print("  polar:", [(x["protein_chain"], x["resname"] if "resname" in x else x["protein_resname"],
                            x["uniprot_pos"], x["protein_atom"], x["ligand_atom"], x["distance_A"])
                           for x in ligand["polar_contacts"]])
