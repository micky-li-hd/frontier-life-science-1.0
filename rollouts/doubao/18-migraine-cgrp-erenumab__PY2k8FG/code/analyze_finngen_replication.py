import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path("/app")
REGION = ROOT / "data/raw/gwas/regions"
OUT = ROOT / "analysis/tables"
coords = json.loads((REGION / "manifest.json").read_text())["gene_coordinates"]
flanks = [0, 100_000, 500_000, 1_000_000]


def read_finngen(path):
    records = []
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        try:
            pvalue = float(fields[6])
            beta = float(fields[8])
            se = float(fields[9])
        except (ValueError, IndexError):
            continue
        if not (0 < pvalue <= 1) or not math.isfinite(beta + se):
            continue
        rsid = fields[4].split(",")[0] if fields[4] else f"{fields[0]}:{fields[1]}:{fields[2]}:{fields[3]}"
        records.append({
            "chrom": fields[0], "pos": int(fields[1]), "ref": fields[2], "alt": fields[3],
            "rsid": rsid, "p": pvalue, "beta_alt": beta, "se": se,
            "maf": min(float(fields[10]), 1 - float(fields[10])) if fields[10] != "NA" else float("nan"),
        })
    return records


summary_rows = []
for path in sorted(REGION.glob("FinnGen_R11_G6_MIGRAINE_*_plus1Mb.tsv")):
    gene = path.name.split("_")[-2]
    records = read_finngen(path)
    locus = coords[gene]
    for flank in flanks:
        selected = [r for r in records if locus["start"] - flank <= r["pos"] <= locus["end"] + flank]
        if not selected:
            continue
        lead = min(selected, key=lambda r: r["p"])
        summary_rows.append({
            "dataset": "FinnGen_R11_G6_MIGRAINE", "gene": gene, "flank_bp": flank,
            "n_variants": len(selected), "min_p": lead["p"],
            "bonferroni_p": min(1, lead["p"] * len(selected)),
            "n_p_lt_1e5": sum(r["p"] < 1e-5 for r in selected),
            "n_p_lt_5e8": sum(r["p"] < 5e-8 for r in selected),
            "lead_rsid": lead["rsid"], "lead_pos": lead["pos"],
            "lead_beta_alt": lead["beta_alt"], "lead_se": lead["se"],
        })
summary = pd.DataFrame(summary_rows)
summary.to_csv(OUT / "finngen_locus_windows.csv", index=False)
for gene in ["CALCA", "CALCB", "CALCRL", "RAMP1", "CALCR"]:
    subset = summary[(summary.gene == gene) & summary.flank_bp.isin([0, 100_000, 500_000, 1_000_000])]
    for _, row in subset.iterrows():
        print(f"{gene:6s} +/-{int(row.flank_bp):7d} n={int(row.n_variants):5d} minP={row.min_p:.6g} "
              f"Bonf={row.bonferroni_p:.4g} n<5e-8={int(row.n_p_lt_5e8)} lead={row.lead_rsid}:{row.lead_pos}")

selected_ids = ["rs5242", "rs1496162", "rs7121833", "rs7943502", "rs840568", "rs6746771", "rs17705966", "rs62172421"]
replication = []
for gene in ["CALCA", "CALCRL", "RAMP1"]:
    for dataset in ["GCST90000016", "GCST90468142"]:
        path = REGION / f"{dataset}_{gene}_plus1Mb.tsv"
        for line in path.read_text().splitlines():
            fields = line.split("\t")
            rsid = next((x for x in fields[8:] if x.startswith("rs")), "")
            if rsid not in selected_ids:
                continue
            pvalue = float(fields[7])
            allele = fields[2]
            other = fields[3]
            if dataset == "GCST90468142":
                beta = float(fields[4]); se = float(fields[5]); measure = "beta"
            else:
                odds_ratio = float(fields[4])
                z = norm.isf(pvalue / 2)
                beta = math.log(odds_ratio) if odds_ratio > 0 else float("nan")
                se = abs(beta / z) if z > 0 else float("nan")
                measure = "log_OR_inferred_se"
            replication.append({
                "rsid": rsid, "gene": gene, "dataset": dataset, "pos": int(fields[1]),
                "effect_allele": allele, "other_allele": other, "p": pvalue,
                "effect": beta, "se": se, "measure": measure,
            })
    path = REGION / f"FinnGen_R11_G6_MIGRAINE_{gene}_plus1Mb.tsv"
    if path.exists():
        for record in read_finngen(path):
            if record["rsid"] not in selected_ids:
                continue
            replication.append({
                "rsid": record["rsid"], "gene": gene, "dataset": "FinnGen_R11", "pos": record["pos"],
                "effect_allele": record["alt"], "other_allele": record["ref"], "p": record["p"],
                "effect": record["beta_alt"], "se": record["se"], "measure": "beta_alt",
            })
rep = pd.DataFrame(replication).drop_duplicates(["rsid", "dataset"])
rep.to_csv(OUT / "cross_cohort_selected_variants.csv", index=False)
print("\n### Selected variants")
for rsid in selected_ids:
    subset = rep[rep.rsid == rsid]
    if subset.empty:
        continue
    print(rsid)
    for _, row in subset.iterrows():
        print(f"  {row.dataset:22s} p={row.p:.6g} effect={row.effect:.6g} se={row.se:.6g} allele={row.effect_allele}/{row.other_allele}")


if __name__ == "__main__":
    pass
