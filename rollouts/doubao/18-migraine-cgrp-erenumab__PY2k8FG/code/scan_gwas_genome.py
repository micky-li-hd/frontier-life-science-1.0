import gzip
import json
import math
from array import array
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path("/app")
PATH = ROOT / "data/raw/gwas/GCST90468142.h.tsv.gz"
OUT = ROOT / "analysis/tables"
chi2_all = array("d")
chi2_common = array("d")
significant = []
n_rows = 0
n_valid = 0
n_common = 0
p_1e5 = 0
p_5e8 = 0
chrom_order = {str(i): i for i in range(1, 23)}

with gzip.open(PATH, "rt") as handle:
    for line in handle:
        n_rows += 1
        fields = line.rstrip("\n").split("\t")
        try:
            pvalue = float(fields[7])
            eaf = float(fields[6])
        except (ValueError, IndexError):
            continue
        if not (0 < pvalue <= 1):
            continue
        n_valid += 1
        z2 = float(norm.isf(pvalue / 2) ** 2)
        chi2_all.append(z2)
        if math.isfinite(eaf) and 0.01 <= eaf <= 0.99:
            chi2_common.append(z2)
            n_common += 1
        if pvalue < 1e-5:
            p_1e5 += 1
        if pvalue < 5e-8:
            p_5e8 += 1
            rsid = next((x for x in fields[9:] if x.startswith("rs")), fields[8])
            significant.append({
                "chrom": fields[0], "pos": int(fields[1]), "rsid": rsid,
                "p": pvalue, "beta": float(fields[4]), "se": float(fields[5]),
                "eaf": eaf, "allele1": fields[2], "allele2": fields[3],
            })

all_values = np.frombuffer(chi2_all, dtype=np.float64)
common_values = np.frombuffer(chi2_common, dtype=np.float64)
lambda_all = float(np.median(all_values) / 0.4549364231195728)
lambda_common = float(np.median(common_values) / 0.4549364231195728)
sig = pd.DataFrame(significant)
sig.to_csv(OUT / "GCST90468142_genome_wide_significant_variants.csv", index=False)

leads = []
if not sig.empty:
    sig["chrom_order"] = sig.chrom.map(chrom_order).fillna(99).astype(int)
    ordered = sig.sort_values(["p", "chrom_order", "pos"]).reset_index(drop=True)
    for _, row in ordered.iterrows():
        same_chrom = [x for x in leads if x["chrom"] == row.chrom]
        if all(abs(row.pos - x["pos"]) > 1_000_000 for x in same_chrom):
            leads.append(row.to_dict())
lead_frame = pd.DataFrame(leads)
lead_frame.to_csv(OUT / "GCST90468142_distance_clumped_leads_1Mb.csv", index=False)

summary = {
    "file": str(PATH.relative_to(ROOT)),
    "rows_read": n_rows,
    "valid_p_values": n_valid,
    "common_variants_MAF_at_least_0.01": n_common,
    "genomic_inflation_lambda_all": lambda_all,
    "genomic_inflation_lambda_common": lambda_common,
    "n_p_lt_1e-5": p_1e5,
    "n_p_lt_5e-8": p_5e8,
    "n_distance_clumped_leads_1Mb": len(leads),
    "clumping_rule": "Sort p<5e-8 variants by p; a new lead must be >1 Mb from every selected lead on same chromosome",
}
(OUT / "GCST90468142_genome_scan_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
if leads:
    print(lead_frame.sort_values(["chrom_order", "pos"])[["chrom", "pos", "rsid", "p", "beta", "se"]].head(100).to_string(index=False))
