#!/usr/bin/env python3
"""Create a compact, checkable summary of every quantitative result used in the report."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "data/processed"
g = json.load((P / "genetics_summary.json").open())
s = json.load((P / "structure_summary.json").open())
o = json.load((P / "overlap_summary.json").open())
c = json.load((P / "clinical_summary.json").open())
sub = json.load((P / "submission_summary.json").open())
gnomad = json.load((ROOT / "data/raw/gnomad_PKLR_variants_r4.json").open())["data"]["gene"]["variants"]
vep = json.load((ROOT / "data/raw/vep_PKLR_all.json").open())


def subset(d):
    keys = ["n_records", "class_counts", "review_counts", "so_counts", "n_scv",
            "multi_submitter_no_conflicts", "matched_gnomad", "af_median", "af_max",
            "sum_homozygote_counts_not_unique_people"]
    return {key: d.get(key) for key in keys}


replicated = {x["variation_id"]: x for x in sub["replicated_deficiency_only_plp_variants"]}
result = {
    "clinvar": {
        "file_date": g["clinvar_file_date"],
        "locus_hg38": {"chrom": "1", "start": g["region"][0], "end": g["region"][1]},
        "n_pklr_vcf_records": g["n_all_pklr_records"],
        "n_gnomad_variants_returned": len(gnomad),
        "n_vep_records": len(vep),
        "all_gene": subset(g["all_gene"]),
        "deficiency_any": subset(g["deficiency_any_listed"]),
        "deficiency_exact_single_condition": subset(g["deficiency_exact_single_condition"]),
        "high_confidence_deficiency_plp": subset(g["deficiency_any_high_confidence_PLP"]),
        "all_gene_nonzero_af_mwu": g["all_gene_nonzero_AF_mwu"],
        "deficiency_nonzero_af_mwu": g["deficiency_any_nonzero_AF_mwu"],
        "all_gene_detection_fisher": g["all_gene_detection_fisher"],
        "deficiency_detection_fisher": g["deficiency_any_detection_fisher"],
    },
    "submissions": {
        "all": sub["all_rows"],
        "deficiency_mentioned": sub["deficiency_mentioned_all"],
        "deficiency_only": sub["deficiency_only_all"],
        "deficiency_only_contributing": sub["deficiency_only_contributing"],
        "replicated_variation_ids": list(replicated),
        "R486W_VCV1513": replicated.get("1513"),
        "R510Q_VCV1511": replicated.get("1511"),
    },
    "drug_target": {
        "pubchem_cid": s["pubchem_cid"],
        "inchikey_match": s["inchikey_match"],
        "structures": {},
    },
    "overlap": {
        "n_with_vep_protein_position": o["n_with_vep_protein_position"],
        "pocket_hit_class_counts": o["pocket_hit_class_counts"],
        "pocket_plp": [{k: x[k] for k in ("vcf_id", "protein_pos", "amino_acids", "consequences",
                                          "classification", "review_status", "conditions", "n_scv")}
                       for x in o["pocket_plp"]],
        "high_confidence_deficiency_plp": {
            k: o["high_confidence_deficiency_plp"][k]
            for k in ("n", "n_with_protein_position", "n_in_pocket", "n_in_functional_sites")
        },
        "pkm_identical_contact_positions": o["pkm_conservation_at_pklr_contacts"]["n_identical"],
        "pkm_contact_positions": o["pkm_conservation_at_pklr_contacts"]["n_contacts"],
    },
    "clinical": c,
}

for pdb, d in s["structures"].items():
    result["drug_target"]["structures"][pdb] = {
        "description": d["description"],
        "sequence_positions_compared": d["sequence_positions_compared_to_P30613"],
        "sequence_mismatches": d["sequence_mismatches"],
        "n_wv2": d["n_wv2_ligands"],
        "contact_positions": [x["uniprot_pos"] for x in d["union_contact_residues_4_5A"]],
        "validation": d["validation"],
        "ligands": [{
            "chain": x["ligand_chain"],
            "resnum": x["ligand_resnum"],
            "protein_chains": sorted({c["protein_chain"] for c in x["contacts"]}),
            "nearest_functional_site": x["nearest_annotated_functional_site"],
            "nearest_fbp": x["nearest_fbp"],
            "polar_contacts": x["polar_contacts"],
        } for x in d["ligands"]],
    }

# Hard assertions catch accidental changes in the selected input/analysis versions.
assert g["n_all_pklr_records"] == 488
assert g["deficiency_any_listed"]["n_records"] == 153
assert g["deficiency_any_high_confidence_PLP"]["n_records"] == 24
assert sub["all_rows"]["n_scv_rows"] == 969
assert sub["deficiency_only_contributing"]["plp_scv_rows"] == 89
assert s["inchikey_match"] is True
assert all(d["sequence_mismatches"] == 0 for d in s["structures"].values())
assert o["high_confidence_deficiency_plp"]["n_in_pocket"] == 0
assert c["NCT03548220_hb_response"]["groups"][1]["derived_responders"] == 16

out = P / "key_results.json"
out.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
print(f"\nwrote {out}")
