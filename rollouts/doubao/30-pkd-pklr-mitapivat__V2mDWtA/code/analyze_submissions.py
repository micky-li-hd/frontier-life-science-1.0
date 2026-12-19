#!/usr/bin/env python3
"""Summarize structured ClinVar SCV phenotypes without using free-text interpretations."""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"

rows = list(csv.DictReader((RAW / "clinvar_PKLR_submissions.tsv").open(), delimiter="\t"))
annotated = {r["vcf_id"]: r for r in csv.DictReader((OUT / "clinvar_pklr_vep_annotated.tsv").open(), delimiter="\t")}
DEFICIENCY = "Deficiency of pyruvate kinase"
HYPERACTIVITY = "Pyruvate kinase hyperactivity"


def phenotypes(row):
    result = []
    for item in row["ReportedPhenotypeInfo"].split(";"):
        if not item:
            continue
        result.append(item.split(":", 1)[1] if ":" in item else item)
    return result


def significance_group(value):
    value = value.lower()
    if value in {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}:
        return "P/LP"
    if value in {"benign", "likely benign", "benign/likely benign"}:
        return "B/LB"
    if "uncertain" in value:
        return "VUS"
    if "conflict" in value:
        return "conflicting"
    return "other"


def subset_summary(subset):
    plp = [r for r in subset if significance_group(r["ClinicalSignificance"]) == "P/LP"]
    by_variant = defaultdict(list)
    for row in plp:
        by_variant[row["VariationID"]].append(row)
    return {
        "n_scv_rows": len(subset),
        "n_variation_ids": len({r["VariationID"] for r in subset}),
        "significance_counts": dict(Counter(significance_group(r["ClinicalSignificance"]) for r in subset)),
        "n_unique_submitters": len({r["Submitter"] for r in subset}),
        "plp_scv_rows": len(plp),
        "plp_variation_ids": len(by_variant),
        "plp_clinical_testing_rows": sum(r["CollectionMethod"] == "clinical testing" for r in plp),
        "plp_literature_only_rows": sum(r["CollectionMethod"] == "literature only" for r in plp),
        "plp_review_counts": dict(Counter(r["ReviewStatus"] for r in plp)),
        "variants_with_at_least_2_plp_scvs": sum(len(v) >= 2 for v in by_variant.values()),
        "variants_with_at_least_3_plp_scvs": sum(len(v) >= 3 for v in by_variant.values()),
    }


def compact_row(row):
    return {
        "scv": row["SCV"],
        "significance": row["ClinicalSignificance"],
        "phenotypes": phenotypes(row),
        "review_status": row["ReviewStatus"],
        "collection_method": row["CollectionMethod"],
        "submitter": row["Submitter"],
        "contributes_to_aggregate": row["ContributesToAggregateClassification"],
    }


summary = {
    "n_rows": len(rows),
    "n_variation_ids": len({r["VariationID"] for r in rows}),
    "note": "SCV counts are submissions, not independent patients. Free-text descriptions and explanations were not parsed.",
    "all_rows": subset_summary(rows),
    "contributing_yes": subset_summary([r for r in rows if r["ContributesToAggregateClassification"] == "yes"]),
    "deficiency_mentioned_all": subset_summary([r for r in rows if DEFICIENCY in phenotypes(r)]),
    "deficiency_only_all": subset_summary([r for r in rows if phenotypes(r) == [DEFICIENCY]]),
    "deficiency_only_contributing": subset_summary([
        r for r in rows if phenotypes(r) == [DEFICIENCY] and r["ContributesToAggregateClassification"] == "yes"
    ]),
    "hyperactivity_only_all": subset_summary([r for r in rows if phenotypes(r) == [HYPERACTIVITY]]),
    "both_deficiency_and_hyperactivity_all": subset_summary([
        r for r in rows if DEFICIENCY in phenotypes(r) and HYPERACTIVITY in phenotypes(r)
    ]),
}

# Variant-level replication among contributing, deficiency-only P/LP submissions.
by_variant = defaultdict(list)
for row in rows:
    if (phenotypes(row) == [DEFICIENCY]
            and significance_group(row["ClinicalSignificance"]) == "P/LP"
            and row["ContributesToAggregateClassification"] == "yes"):
        by_variant[row["VariationID"]].append(row)
replicated = []
for variation_id, submissions in sorted(by_variant.items(), key=lambda item: (-len(item[1]), item[0])):
    if len(submissions) < 2:
        continue
    ann = annotated.get(variation_id, {})
    replicated.append({
        "variation_id": variation_id,
        "n_deficiency_only_plp_scvs": len(submissions),
        "n_unique_submitters": len({r["Submitter"] for r in submissions}),
        "protein_pos": ann.get("vep_protein_pos"),
        "amino_acids": ann.get("vep_amino_acids"),
        "consequences": ann.get("vep_consequences"),
        "aggregate_classification": ann.get("classification_raw"),
        "gnomad_af": float(ann["population_af"]) if ann.get("population_af") else None,
        "gnomad_ac": int(ann["population_ac"]) if ann.get("population_ac") else None,
        "gnomad_an": int(ann["population_an"]) if ann.get("population_an") else None,
        "gnomad_homozygotes": int(ann["population_hom"]) if ann.get("population_hom") else None,
        "expected_hom_hwe": float(ann["expected_hom_hwe"]) if ann.get("expected_hom_hwe") else None,
    })
summary["replicated_deficiency_only_plp_variants"] = replicated

# Structured audit of alleles relevant to frequency/phenotype-label complications.
summary["key_variant_audit"] = {}
for variation_id in ["1513", "1511", "235407", "983093", "1510"]:
    summary["key_variant_audit"][variation_id] = [
        compact_row(r) for r in rows if r["VariationID"] == variation_id
    ]

with (OUT / "submission_summary.json").open("w") as handle:
    json.dump(summary, handle, indent=2)

for key in ["all_rows", "deficiency_mentioned_all", "deficiency_only_all",
            "deficiency_only_contributing", "hyperactivity_only_all",
            "both_deficiency_and_hyperactivity_all"]:
    print(key, json.dumps(summary[key], sort_keys=True))
print("replicated variants", json.dumps(replicated, indent=2))
