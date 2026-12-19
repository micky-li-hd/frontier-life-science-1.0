#!/usr/bin/env python3
"""Parse variant-level phenotype assertions from an Ensembl phenotype-region dump."""
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TABLES = ROOT / "analysis" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)

source = RAW / "ensembl_MYH7_phenotype_region.json"
data = json.loads(source.read_text())
rows = {}
for record in data:
    variant_id = record["id"]
    for assoc in record.get("phenotype_associations", []):
        description = assoc.get("description", "")
        if not ("hypertrophic" in description.lower() and "cardiomyopathy" in description.lower()):
            continue
        if assoc.get("source") != "ClinVar":
            continue
        attrs = assoc.get("attributes", {})
        rcv = attrs.get("external_id", "")
        location = assoc.get("location", "")
        match = re.fullmatch(r"14:(\d+)-(\d+)", location)
        if not match:
            continue
        start, end = map(int, match.groups())
        key = (rcv or f"{variant_id}|{location}|{attrs.get('risk_allele', '')}",
               variant_id, start, end, attrs.get("risk_allele", ""))
        row = {
            "rcv": rcv,
            "variant_id": variant_id,
            "start": start,
            "end": end,
            "risk_allele": attrs.get("risk_allele", ""),
            "significance": attrs.get("clinical_significance", "not provided").lower(),
            "description": description,
            "associated_gene": attrs.get("associated_gene", ""),
        }
        # Preserve distinct RCVs; repeated identical rows are not independent.
        rows[key] = row

rows = list(rows.values())

def group(sig):
    if sig in {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}:
        return "P/LP"
    if sig in {"benign", "likely benign", "benign/likely benign"}:
        return "B/LB"
    if "conflicting" in sig:
        return "conflicting"
    if sig == "uncertain significance":
        return "VUS"
    return "other"

for row in rows:
    row["group"] = group(row["significance"])

with (TABLES / "clinvar_hcm_assertions.json").open("w") as handle:
    json.dump(rows, handle, indent=2)

print("unique HCM ClinVar RCV/variant/allele rows:", len(rows))
print("unique RCVs:", len({r["rcv"] for r in rows if r["rcv"]}))
print("unique variant IDs:", len({r["variant_id"] for r in rows}))
print("groups:", Counter(r["group"] for r in rows))
print("significances:", Counter(r["significance"] for r in rows))
print("HCM descriptions:", Counter(r["description"] for r in rows).most_common())
snvs = [r for r in rows if r["start"] == r["end"] and len(r["risk_allele"]) == 1
        and r["risk_allele"] in "ACGT"]
print("single-base exact-location allele rows:", len(snvs))
print("single-base unique locus alleles:", len({(r["start"], r["risk_allele"]) for r in snvs}))
for grp in ["P/LP", "VUS", "B/LB", "conflicting", "other"]:
    subset = [r for r in snvs if r["group"] == grp]
    print(grp, "rows", len(subset), "unique locus alleles",
          len({(r["start"], r["risk_allele"]) for r in subset}),
          "unique rs/variant IDs", len({r["variant_id"] for r in subset}))
