#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("/app")
OUT = ROOT / "analysis" / "tables"
LOG = ROOT / "analysis" / "logs" / "gwas_gene_and_region_summary.log"
ACLY_START = 41_866_916
ACLY_END = 41_930_551
TRATS = {
    "LDL": ROOT / "data/raw/gwas/GCST90018961_chr17_39.5_42.5Mb.tsv",
    "CAD": ROOT / "data/raw/gwas/GCST90132314_chr17_39.5_42.5Mb.tsv",
}


def main():
    lines = []
    summary = {}
    for trait, path in TRATS.items():
        df = pd.read_csv(path, sep="\t", low_memory=False)
        for col in ["base_pair_location", "beta", "standard_error", "p_value", "effect_allele_frequency"]:
            df[col] = pd.to_numeric(df[col], errors="coerce")
        for col in ["cases", "n"]:
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors="coerce")
        df = df.dropna(subset=["base_pair_location", "p_value"]).copy()
        df["base_pair_location"] = df["base_pair_location"].astype(int)
        gene = df[df.base_pair_location.between(ACLY_START, ACLY_END)].copy()
        gene = gene.sort_values("p_value")
        gene.to_csv(OUT / f"gwas_{trait.lower()}_acly_gene_variants.tsv", sep="\t", index=False)
        top = df.nsmallest(20, "p_value").copy()
        top.to_csv(OUT / f"gwas_{trait.lower()}_region_top20.tsv", sep="\t", index=False)
        significant = df[df.p_value < 5e-8].sort_values("base_pair_location")
        significant.to_csv(OUT / f"gwas_{trait.lower()}_region_p_lt_5e8.tsv", sep="\t", index=False)
        best_gene = gene.iloc[0]
        best_region = df.loc[df.p_value.idxmin()]
        result = {
            "region_rows": int(len(df)),
            "acly_gene_rows": int(len(gene)),
            "acly_gene_min_p": float(best_gene.p_value),
            "acly_gene_top_rsid": str(best_gene.rsid),
            "acly_gene_top_pos": int(best_gene.base_pair_location),
            "acly_gene_top_ea": str(best_gene.effect_allele),
            "acly_gene_top_oa": str(best_gene.other_allele),
            "acly_gene_top_beta": float(best_gene.beta),
            "acly_gene_top_se": float(best_gene.standard_error),
            "acly_gene_top_eaf": float(best_gene.effect_allele_frequency),
            "acly_gene_n_p_lt_5e8": int((gene.p_value < 5e-8).sum()),
            "acly_gene_bonferroni_alpha_0.05": 0.05 / len(gene),
            "acly_gene_min_p_times_n": float(min(best_gene.p_value * len(gene), 1.0)),
            "acly_plusminus50kb_n_p_lt_5e8": int(
                (
                    (df.p_value < 5e-8)
                    & df.base_pair_location.between(ACLY_START - 50_000, ACLY_END + 50_000)
                ).sum()
            ),
            "region_n_p_lt_5e8": int(len(significant)),
            "region_p_lt_5e8_min_pos": int(significant.base_pair_location.min()) if len(significant) else None,
            "region_p_lt_5e8_max_pos": int(significant.base_pair_location.max()) if len(significant) else None,
            "region_top_rsid": str(best_region.rsid),
            "region_top_pos": int(best_region.base_pair_location),
            "region_top_p": float(best_region.p_value),
            "region_top_beta": float(best_region.beta),
            "region_top_se": float(best_region.standard_error),
            "region_top_eaf": float(best_region.effect_allele_frequency),
        }
        if "cases" in df.columns:
            result["cases_min"] = float(df.cases.min())
            result["cases_max"] = float(df.cases.max())
        if "n" in df.columns:
            result["n_min"] = float(df.n.min())
            result["n_max"] = float(df.n.max())
        summary[trait] = result
        lines.append(f"[{trait}] {path}")
        for key, value in result.items():
            lines.append(f"{key}: {value}")
        lines.append(
            f"ACLY-gene minimum passes Bonferroni for {len(gene)} tested variants: "
            f"{bool(best_gene.p_value < 0.05 / len(gene))}"
        )
        lines.append(f"Top 10 ACLY-gene variants for {trait}:")
        cols = ["rsid", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "p_value", "effect_allele_frequency"]
        lines.append(gene[cols].head(10).to_string(index=False))
        lines.append("")
    (OUT / "gwas_gene_region_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    LOG.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
