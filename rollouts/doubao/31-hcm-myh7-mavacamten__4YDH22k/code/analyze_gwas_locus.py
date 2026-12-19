#!/usr/bin/env python3
"""Query HCM GWAS summary stats at MYH7 and analyze only downloaded numeric rows."""
import csv
import math
import re
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis" / "tables"
from genomic_config import MYH6, MYH7, MYH7_START, MYH7_END
URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
       "GCST90435001-GCST90436000/GCST90435254/harmonised/GCST90435254.h.tsv.gz")
FIELDS = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta",
          "standard_error", "effect_allele_frequency", "p_value", "variant_id", "rsid",
          "rs_id", "hetpval", "n", "hm_coordinate_conversion", "hm_code"]
FETCH_START, FETCH_END = MYH7_START - 50000, MYH7_END + 50000

for attempt in range(4):
    try:
        tabix = pysam.TabixFile(URL, index=URL + ".tbi")
        rows = []
        for line in tabix.fetch("14", FETCH_START, FETCH_END):
            values = line.rstrip("\n").split("\t")
            if len(values) != len(FIELDS):
                raise RuntimeError(f"Unexpected GWAS field count {len(values)}: {line[:200]}")
            rows.append(dict(zip(FIELDS, values)))
        break
    except Exception:
        if attempt == 3:
            raise
        time.sleep(3 * (attempt + 1))

with (OUT / "hcm_gwas_myh7_50kb.tsv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

df = pd.DataFrame(rows)
for col in ["base_pair_location", "beta", "standard_error", "effect_allele_frequency",
            "p_value", "hetpval", "n"]:
    df[col] = pd.to_numeric(df[col], errors="coerce")
df = df.dropna(subset=["base_pair_location", "beta", "standard_error", "p_value"])
df = df[(df.standard_error > 0) & (df.p_value > 0) & (df.p_value <= 1)]
df["recomputed_p"] = 2 * norm.sf(np.abs(df.beta / df.standard_error))
df["log10p"] = -np.log10(df.p_value)
df["in_gene_body"] = df.base_pair_location.between(MYH7_START, MYH7_END)

studies_path = ROOT / "data" / "raw" / "gwas_hcm_studies.json"
study_metadata = json.loads(studies_path.read_text())
study = next(s for s in study_metadata["_embedded"]["studies"]
             if s["accession_id"] == "GCST90435254")
case_count = control_count = 0
for match in re.finditer(r"([\d][\d,]*)\s+[A-Za-z ]*?\b(cases|controls)\b",
                         study["initial_sample_size"]):
    count = int(match.group(1).replace(",", ""))
    if match.group(2) == "cases":
        case_count += count
    else:
        control_count += count
print(f"study metadata cases={case_count}, controls={control_count}, total={case_count + control_count}")
summary = {"study": "GCST90435254", "assembly": MYH7["assembly"], "fetched_rows": len(df),
           "locus": {"chrom": MYH7["chrom"], "MYH7_start": MYH7_START, "MYH7_end": MYH7_END,
                     "MYH6_start": MYH6["start"], "MYH6_end": MYH6["end"],
                     "MYH7_strand": MYH7["strand"],
                     "canonical_transcript": MYH7["canonical_transcript"]},
           "cases": case_count, "controls": control_count,
           "max_abs_log10_p_difference_recomputed": float(np.max(np.abs(
               np.log10(df.p_value) - np.log10(df.recomputed_p))))}
print("valid rows in +/-50kb:", len(df))
print("max |log10 reported p - log10 beta/se p|:",
      summary["max_abs_log10_p_difference_recomputed"])

for name, start, end in [
    ("gene_body", MYH7_START, MYH7_END),
    ("plus_minus_10kb", MYH7_START - 10000, MYH7_END + 10000),
    ("plus_minus_50kb", FETCH_START, FETCH_END),
]:
    sub = df[df.base_pair_location.between(start, end)].copy()
    n = len(sub)
    if not n:
        continue
    minrow = sub.loc[sub.p_value.idxmin()]
    ordered = np.sort(sub.p_value.to_numpy())
    bh = ordered * n / np.arange(1, n + 1)
    bh = np.minimum.accumulate(bh[::-1])[::-1].clip(max=1)
    min_q = float(bh.min())
    result = {
        "n_variants": int(n), "min_p": float(minrow.p_value),
        "min_p_bonferroni": float(min(minrow.p_value * n, 1)), "min_bh_q": min_q,
        "n_p_lt_0.05": int((sub.p_value < 0.05).sum()),
        "n_p_lt_5e-8": int((sub.p_value < 5e-8).sum()),
        "lead": {k: (str(minrow[k]) if k in {"effect_allele", "other_allele", "rsid", "variant_id"}
                     else float(minrow[k]) if isinstance(minrow[k], (np.floating, float))
                     else int(minrow[k]) if isinstance(minrow[k], (np.integer, int))
                     else str(minrow[k]))
                 for k in ["base_pair_location", "effect_allele", "other_allele", "beta",
                           "standard_error", "effect_allele_frequency", "p_value", "rsid", "n"]},
    }
    lead_pos = int(minrow.base_pair_location)
    if MYH6["start"] <= lead_pos <= MYH6["end"]:
        lead_gene = "MYH6"
    elif MYH7_START <= lead_pos <= MYH7_END:
        lead_gene = "MYH7"
    else:
        lead_gene = "outside_MYH6_or_MYH7_bodies"
    result["lead"]["gene_body"] = lead_gene
    summary[name] = result
    print(f"\n{name}: n={n}, min p={result['min_p']:.6g}, "
          f"Bonferroni={result['min_p_bonferroni']:.6g}, BH q={min_q:.6g}, "
          f"p<0.05={result['n_p_lt_0.05']}, p<5e-8={result['n_p_lt_5e-8']}")

    print("lead:", result["lead"])

# Direct overlap between the HCM assertion alleles and downloaded GWAS alleles.
integrated_path = OUT / "hcm_locus_alleles_integrated.tsv"
if integrated_path.exists():
    hcm = pd.read_csv(integrated_path, sep="\t")
    gwas_pairs = set()
    for row in df.itertuples():
        for allele in (row.effect_allele, row.other_allele):
            if isinstance(allele, str):
                gwas_pairs.add((int(row.base_pair_location), allele))
    matched = hcm[[(int(row.pos), row.alt) in gwas_pairs for row in hcm.itertuples()]]
    overlap = {
        "n_hcm_locus_alt": int(len(hcm)),
        "n_exact_pos_alt_matches": int(len(matched)),
        "by_analysis_group": {str(k): int(v) for k, v in
                              matched.analysis_group.value_counts().items()},
        "n_plp_matches": int((matched.analysis_group == "P/LP (any)").sum()),
    }
    summary["hcm_gwas_overlap"] = overlap
    print("\nHCM/GWAS exact position-alt overlap (either GWAS allele):", overlap)

# Show the ten smallest p-values for traceability.
print("\ntop ten by p:")
print(df.nsmallest(10, "p_value")[["base_pair_location", "rsid", "effect_allele", "other_allele",
                                    "beta", "standard_error", "effect_allele_frequency", "p_value", "n"]]
      .to_string(index=False))
(OUT / "hcm_gwas_summary.json").write_text(json.dumps(summary, indent=2))
