#!/usr/bin/env python3
import csv
import json
import math
import re
import urllib.parse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)

GENE = "PKLR:5313"
DEFICIENCY = "Deficiency_of_pyruvate_kinase"
PATHOGENIC = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
BENIGN = {"Benign", "Likely_benign", "Benign/Likely_benign"}
CONFLICTING = {"Conflicting_classifications_of_pathogenicity"}


def parse_info(text):
    info = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = True
    return info


def classification_group(value):
    if value in PATHOGENIC:
        return "P/LP"
    if value in BENIGN:
        return "B/LB"
    if value in CONFLICTING:
        return "conflicting"
    if value == "Uncertain_significance":
        return "VUS"
    return "other"


def so_group(mc):
    terms = set(re.findall(r"SO:\d+\|([^,]+)", mc or ""))
    if terms & {"nonsense", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant"}:
        return "truncating/splice"
    if "missense_variant" in terms:
        return "missense"
    if "inframe_deletion" in terms or "inframe_insertion" in terms:
        return "inframe indel"
    if "synonymous_variant" in terms:
        return "synonymous"
    if terms & {"intron_variant", "3_prime_UTR_variant", "5_prime_UTR_variant", "genic_upstream_transcript_variant"}:
        return "noncoding"
    return "other"


def protein_position(hgvsp):
    if not hgvsp:
        return None
    match = re.search(r"p\.[A-Za-z*]+(\d+)", hgvsp)
    return int(match.group(1)) if match else None


records = []
with (RAW / "clinvar_PKLR_region.vcf").open() as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        info = parse_info(fields[7])
        if GENE not in info.get("GENEINFO", "").split("|") and GENE not in info.get("GENEINFO", "").split(","):
            # GENEINFO is usually gene:id separated by | for multiple genes.
            if not any(part == GENE for part in info.get("GENEINFO", "").split("|")):
                continue
        conditions = [urllib.parse.unquote(x) for x in info.get("CLNDN", "").split("|") if x]
        scvs = [x for x in info.get("CLNSIGSCV", "").split("|") if x]
        chrom, pos, vid, ref, alt = fields[0], int(fields[1]), fields[2], fields[3], fields[4]
        records.append({
            "chrom": chrom,
            "pos": pos,
            "vcf_id": vid,
            "ref": ref,
            "alt": alt,
            "allele_id": info.get("ALLELEID"),
            "classification_raw": info.get("CLNSIG", ""),
            "class_group": classification_group(info.get("CLNSIG")),
            "review_status": info.get("CLNREVSTAT", ""),
            "conditions": conditions,
            "n_scv": len(scvs),
            "origin": info.get("ORIGIN", ""),
            "mc": info.get("MC", ""),
            "so_group": so_group(info.get("MC", "")),
            "exac_af": float(info["AF_EXAC"]) if info.get("AF_EXAC") not in (None, "") else None,
            "rsid": info.get("RS", ""),
            "hgvs_g": info.get("CLNHGVS", ""),
            "variant_key": f"{chrom}-{pos}-{ref}-{alt}",
        })

gnomad = json.load((RAW / "gnomad_PKLR_variants_r4.json").open())["data"]["gene"]["variants"]
gnomad_by_key = {v["variant_id"]: v for v in gnomad}
for rec in records:
    g = gnomad_by_key.get(rec["variant_key"])
    rec["gnomad_match"] = bool(g)
    rec["gnomad_exome_ac"] = g["exome"]["ac"] if g and g.get("exome") else None
    rec["gnomad_exome_an"] = g["exome"]["an"] if g and g.get("exome") else None
    rec["gnomad_exome_af"] = g["exome"]["af"] if g and g.get("exome") else None
    rec["gnomad_exome_hom"] = g["exome"]["homozygote_count"] if g and g.get("exome") else None
    rec["gnomad_genome_ac"] = g["genome"]["ac"] if g and g.get("genome") else None
    rec["gnomad_genome_an"] = g["genome"]["an"] if g and g.get("genome") else None
    rec["gnomad_genome_af"] = g["genome"]["af"] if g and g.get("genome") else None
    rec["gnomad_genome_hom"] = g["genome"]["homozygote_count"] if g and g.get("genome") else None
    tc = g.get("transcript_consequence") if g else None
    rec["hgvsc_canonical"] = tc.get("hgvsc") if tc else None
    rec["hgvsp_canonical"] = tc.get("hgvsp") if tc else None
    rec["protein_pos"] = protein_position(rec["hgvsp_canonical"])
    rec["gnomad_consequence"] = tc.get("major_consequence") if tc else None

# Prefer exome because all matched records have exome data; fall back to genome only for descriptive AF.
for rec in records:
    if rec["gnomad_exome_af"] is not None:
        rec["population_af"] = rec["gnomad_exome_af"]
        rec["population_ac"] = rec["gnomad_exome_ac"]
        rec["population_an"] = rec["gnomad_exome_an"]
        rec["population_hom"] = rec["gnomad_exome_hom"]
        rec["population_source"] = "gnomAD_exome"
    elif rec["gnomad_genome_af"] is not None:
        rec["population_af"] = rec["gnomad_genome_af"]
        rec["population_ac"] = rec["gnomad_genome_ac"]
        rec["population_an"] = rec["gnomad_genome_an"]
        rec["population_hom"] = rec["gnomad_genome_hom"]
        rec["population_source"] = "gnomAD_genome"
    else:
        rec["population_af"] = None
        rec["population_ac"] = None
        rec["population_an"] = None
        rec["population_hom"] = None
        rec["population_source"] = None
    if rec["population_ac"] is not None and rec["population_an"]:
        rec["expected_hom_hwe"] = rec["population_ac"] ** 2 / (2 * rec["population_an"])
    else:
        rec["expected_hom_hwe"] = None

with (OUT / "clinvar_pklr_joined.tsv").open("w", newline="") as handle:
    fields = list(records[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    for rec in records:
        row = dict(rec)
        row["conditions"] = "|".join(row["conditions"])
        writer.writerow(row)


def summarize(subset):
    out = {"n_records": len(subset)}
    out["class_counts"] = dict(Counter(r["class_group"] for r in subset))
    out["raw_class_counts"] = dict(Counter(r["classification_raw"] for r in subset))
    out["review_counts"] = dict(Counter(r["review_status"] for r in subset))
    out["so_counts"] = dict(Counter(r["so_group"] for r in subset))
    out["n_scv"] = sum(r["n_scv"] for r in subset)
    out["multi_submitter_no_conflicts"] = sum(
        r["review_status"] == "criteria_provided,_multiple_submitters,_no_conflicts" for r in subset
    )
    out["matched_gnomad"] = sum(r["gnomad_match"] for r in subset)
    af = [r["population_af"] for r in subset if r["population_af"] is not None]
    out["af_n"] = len(af)
    out["af_zero"] = sum(x == 0 for x in af)
    out["af_nonzero"] = sum(x > 0 for x in af)
    out["af_median"] = float(np.median(af)) if af else None
    out["af_max"] = max(af) if af else None
    out["sum_homozygote_counts_not_unique_people"] = sum(r["population_hom"] or 0 for r in subset)
    out["records_with_homozygotes"] = [
        {"allele_id": r["allele_id"], "hgvsp": r["hgvsp_canonical"], "hom": r["population_hom"],
         "ac": r["population_ac"], "an": r["population_an"], "class": r["classification_raw"],
         "expected_hom_hwe": r["expected_hom_hwe"]}
        for r in subset if (r["population_hom"] or 0) > 0
    ]
    return out

all_gene = records
deficiency_any = [r for r in records if DEFICIENCY in r["conditions"]]
deficiency_exact = [r for r in records if r["conditions"] == [DEFICIENCY]]
# A cleaner condition-specific subset: exactly one listed trait, avoiding aggregate labels across traits.
# Also report the broader union as sensitivity analysis.

summary = {
    "clinvar_file_date": "2026-12-15",
    "gene": GENE,
    "region": [155279265, 155311443],
    "n_all_pklr_records": len(all_gene),
    "all_gene": summarize(all_gene),
    "deficiency_any_listed": summarize(deficiency_any),
    "deficiency_exact_single_condition": summarize(deficiency_exact),
}

# Compare gnomAD detection frequency for P/LP versus B/LB in the broad deficiency set and all-gene control set.
for label, subset in [("deficiency_any", deficiency_any), ("all_gene", all_gene)]:
    p = [r for r in subset if r["class_group"] == "P/LP" and r["population_af"] is not None]
    b = [r for r in subset if r["class_group"] == "B/LB" and r["population_af"] is not None]
    if p and b:
        table = [[sum(r["population_af"] == 0 for r in p), sum(r["population_af"] > 0 for r in p)],
                 [sum(r["population_af"] == 0 for r in b), sum(r["population_af"] > 0 for r in b)]]
        summary[label + "_detection_fisher"] = {
            "table_PLP_vs_BLB_rows_zero_nonzero": table,
            "odds_ratio": (float(fisher_exact(table).statistic)
                       if math.isfinite(float(fisher_exact(table).statistic)) else None),
            "pvalue": float(fisher_exact(table).pvalue),
            "PLP_median_af": float(np.median([r["population_af"] for r in p])),
            "BLB_median_af": float(np.median([r["population_af"] for r in b])),
            "PLP_n": len(p), "BLB_n": len(b),
        }
        nonzero_p = [r["population_af"] for r in p if r["population_af"] > 0]
        nonzero_b = [r["population_af"] for r in b if r["population_af"] > 0]
        if nonzero_p and nonzero_b:
            test = mannwhitneyu(nonzero_p, nonzero_b, alternative="two-sided")
            summary[label + "_nonzero_AF_mwu"] = {
                "n_PLP": len(nonzero_p), "n_BLB": len(nonzero_b),
                "median_PLP": float(np.median(nonzero_p)), "median_BLB": float(np.median(nonzero_b)),
                "pvalue": float(test.pvalue),
            }

# High-confidence P/LP deficiency variants and their consequences.
hc_plp = [r for r in deficiency_any if r["class_group"] == "P/LP" and
          r["review_status"] == "criteria_provided,_multiple_submitters,_no_conflicts"]
summary["deficiency_any_high_confidence_PLP"] = summarize(hc_plp)
summary["deficiency_any_high_confidence_PLP"]["variants"] = [
    {"allele_id": r["allele_id"], "pos": r["pos"], "ref": r["ref"], "alt": r["alt"],
     "class": r["classification_raw"], "hgvsc": r["hgvsc_canonical"], "hgvsp": r["hgvsp_canonical"],
     "so_group": r["so_group"], "gnomad_af": r["population_af"], "hom": r["population_hom"],
     "ac": r["population_ac"], "an": r["population_an"], "expected_hom_hwe": r["expected_hom_hwe"],
     "n_scv": r["n_scv"]}
    for r in hc_plp
]

with (OUT / "genetics_summary.json").open("w") as handle:
    json.dump(summary, handle, indent=2)

print(json.dumps({k: v for k, v in summary.items() if not k.endswith("variants")}, indent=2))
print("HIGH_CONFIDENCE_VARIANTS")
for v in summary["deficiency_any_high_confidence_PLP"]["variants"]:
    print(json.dumps(v))
