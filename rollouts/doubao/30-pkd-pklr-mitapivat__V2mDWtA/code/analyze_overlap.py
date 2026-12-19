#!/usr/bin/env python3
"""Cross-reference ClinVar alleles, Ensembl protein positions, ligand contacts, and PKM conservation."""

import csv
import json
from collections import Counter
from pathlib import Path

from Bio import Align

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"

rows = list(csv.DictReader((OUT / "clinvar_pklr_joined.tsv").open(), delimiter="\t"))
vep = json.load((RAW / "vep_PKLR_all.json").open())
vep_by_id = {str(item.get("id")): item for item in vep}
structure = json.load((OUT / "structure_summary.json").open())
pocket = {x["uniprot_pos"] for x in structure["structures"]["9WDO"]["union_contact_residues_4_5A"]}
functional_sites = set(structure["functional_site_positions_from_uniprot"])

for row in rows:
    item = vep_by_id.get(row["vcf_id"])
    transcripts = []
    if item:
        transcripts = [t for t in item.get("transcript_consequences", [])
                       if t.get("transcript_id") == "ENST00000342741"]
    transcript = transcripts[0] if transcripts else {}
    protein_start = transcript.get("protein_start")
    try:
        row["vep_protein_pos"] = int(protein_start) if protein_start not in (None, "", "-") else None
    except ValueError:
        row["vep_protein_pos"] = None
    row["vep_amino_acids"] = transcript.get("amino_acids", "")
    row["vep_consequences"] = "|".join(transcript.get("consequence_terms", []))
    row["in_mitapivat_contact_4_5A"] = row["vep_protein_pos"] in pocket
    row["in_uniprot_functional_site"] = row["vep_protein_pos"] in functional_sites
    row["is_deficiency_condition"] = "Deficiency_of_pyruvate_kinase" in row["conditions"].split("|")
    row["is_hc_plp_deficiency"] = (
        row["is_deficiency_condition"]
        and row["class_group"] == "P/LP"
        and row["review_status"] == "criteria_provided,_multiple_submitters,_no_conflicts"
    )

fieldnames = list(rows[0])
with (OUT / "clinvar_pklr_vep_annotated.tsv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)


def variant_brief(row):
    return {
        "vcf_id": row["vcf_id"],
        "allele_id": row["allele_id"],
        "protein_pos": row["vep_protein_pos"],
        "amino_acids": row["vep_amino_acids"],
        "consequences": row["vep_consequences"],
        "classification": row["classification_raw"],
        "review_status": row["review_status"],
        "conditions": row["conditions"],
        "gnomad_af": float(row["population_af"]) if row["population_af"] else None,
        "gnomad_homozygotes": int(row["population_hom"]) if row["population_hom"] else None,
        "n_scv": int(row["n_scv"]),
    }


pocket_hits = [r for r in rows if r["in_mitapivat_contact_4_5A"]]
functional_hits = [r for r in rows if r["in_uniprot_functional_site"]]
hc = [r for r in rows if r["is_hc_plp_deficiency"]]

# Compare the canonical PKLR sequence with canonical PKM solely at the contact positions.
pklr_seq = json.load((RAW / "uniprot_P30613.json").open())["sequence"]["value"]
pkm_seq = json.load((RAW / "uniprot_P14618.json").open())["sequence"]["value"]
aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -5
aligner.extend_gap_score = -0.5
alignment = aligner.align(pklr_seq, pkm_seq)[0]
pklr_to_pkm = {}
for (pklr_start, pklr_end), (pkm_start, pkm_end) in zip(*alignment.aligned):
    for offset in range(pklr_end - pklr_start):
        pklr_to_pkm[int(pklr_start + offset + 1)] = int(pkm_start + offset + 1)
paralog_contacts = []
for pos in sorted(pocket):
    pkm_pos = pklr_to_pkm.get(pos)
    paralog_contacts.append({
        "pklr_pos": pos,
        "pklr_aa": pklr_seq[pos - 1],
        "pkm_pos": pkm_pos,
        "pkm_aa": pkm_seq[pkm_pos - 1] if pkm_pos else None,
        "identical": bool(pkm_pos and pklr_seq[pos - 1] == pkm_seq[pkm_pos - 1]),
    })

summary = {
    "pocket_positions_9WDO_4_5A": sorted(pocket),
    "n_all_records": len(rows),
    "n_with_vep_protein_position": sum(r["vep_protein_pos"] is not None for r in rows),
    "pocket_hit_class_counts": dict(Counter(r["class_group"] for r in pocket_hits)),
    "functional_site_hit_class_counts": dict(Counter(r["class_group"] for r in functional_hits)),
    "pocket_plp": [variant_brief(r) for r in pocket_hits if r["class_group"] == "P/LP"],
    "functional_site_plp": [variant_brief(r) for r in functional_hits if r["class_group"] == "P/LP"],
    "high_confidence_deficiency_plp": {
        "n": len(hc),
        "n_with_protein_position": sum(r["vep_protein_pos"] is not None for r in hc),
        "n_in_pocket": sum(r["in_mitapivat_contact_4_5A"] for r in hc),
        "n_in_functional_sites": sum(r["in_uniprot_functional_site"] for r in hc),
        "variants": [variant_brief(r) for r in hc],
    },
    "pkm_conservation_at_pklr_contacts": {
        "n_contacts": len(paralog_contacts),
        "n_identical": sum(x["identical"] for x in paralog_contacts),
        "mapping": paralog_contacts,
        "interpretation_limit": "Sequence identity does not establish mitapivat binding to PKM or selectivity.",
    },
}
with (OUT / "overlap_summary.json").open("w") as handle:
    json.dump(summary, handle, indent=2)

print("records", summary["n_all_records"], "with protein position", summary["n_with_vep_protein_position"])
print("pocket classes", summary["pocket_hit_class_counts"])
print("pocket P/LP", json.dumps(summary["pocket_plp"], indent=2))
print("high-confidence deficiency P/LP", summary["high_confidence_deficiency_plp"]["n"],
      "mapped", summary["high_confidence_deficiency_plp"]["n_with_protein_position"],
      "pocket", summary["high_confidence_deficiency_plp"]["n_in_pocket"],
      "functional", summary["high_confidence_deficiency_plp"]["n_in_functional_sites"])
print("PKM identical contacts", summary["pkm_conservation_at_pklr_contacts"]["n_identical"],
      "/", summary["pkm_conservation_at_pklr_contacts"]["n_contacts"])
