#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("/app")
GCT = ROOT / "data/raw/gtex/gene_median_tpm.gct.gz"
OUT = ROOT / "analysis/tables"
LOG = ROOT / "analysis/logs/gtex_acly_tissue_and_eqtl.log"
TARGETS = ["ACLY", "SLC27A2", "SLC27A1", "ACSL1", "ACSL3", "ACSL4", "ACSL5", "ACSL6", "ACACA", "ACACB", "FASN", "HMGCR", "LDLR"]
SELECTED = [
    "Liver", "Adipose - Visceral (Omentum)", "Adipose - Subcutaneous",
    "Artery - Aorta", "Artery - Coronary", "Artery - Tibial",
    "Muscle - Skeletal", "Whole Blood", "Heart - Left Ventricle",
    "Kidney - Cortex", "Small Intestine - Terminal Ileum",
]


def main():
    expression = pd.read_csv(GCT, sep="\t", skiprows=2)
    tissues = [c for c in expression.columns if c not in {"Name", "Description"}]
    rows = expression[expression.Description.isin(TARGETS)].copy()
    rows.to_csv(OUT / "gtex_selected_gene_median_tpm.tsv", sep="\t", index=False)
    by_symbol = {r.Description: r for r in rows.itertuples()}
    lines = [f"GTEx median GCT: {expression.shape[0]} genes x {len(tissues)} tissues"]
    for symbol in TARGETS:
        if symbol not in by_symbol:
            continue
        row = by_symbol[symbol]
        series = pd.Series({t: float(rows.loc[rows.Description == symbol, t].iloc[0]) for t in tissues})
        rank = int(series.rank(ascending=False, method="min")["Liver"])
        maximum_tissue = series.idxmax()
        lines.append(
            f"{symbol}: liver={series['Liver']:.6g}; liver_rank_desc={rank}/{len(tissues)}; "
            f"max={series.max():.6g} ({maximum_tissue}); muscle={series['Muscle - Skeletal']:.6g}; "
            f"aorta={series['Artery - Aorta']:.6g}; coronary={series['Artery - Coronary']:.6g}"
        )
    for symbol in ["ACLY", "SLC27A2"]:
        series = pd.Series({t: float(rows.loc[rows.Description == symbol, t].iloc[0]) for t in tissues})
        lines.append(
            f"{symbol} liver/muscle={series['Liver'] / series['Muscle - Skeletal']:.6g}; "
            f"liver/aorta={series['Liver'] / series['Artery - Aorta']:.6g}; "
            f"liver/coronary={series['Liver'] / series['Artery - Coronary']:.6g}"
        )

    for label, filename in [
        ["significant single-tissue", "acly_singleTissueEqtl_all.json"],
        ["conditionally independent", "acly_independentEqtl_all.json"],
    ]:
        records = json.loads((ROOT / "data/raw/gtex" / filename).read_text())["data"]
        liver = [r for r in records if r["tissueSiteDetailId"] == "Liver"]
        tissue_count = len({r["tissueSiteDetailId"] for r in records})
        lines.append(f"GTEx ACLY {label} records: {len(records)} across {tissue_count} tissues; Liver records={len(liver)}")

    lines.append("\nSelected tissue TPM table:")
    lines.append(rows[["Name", "Description"] + SELECTED].to_string(index=False, float_format=lambda x: f"{x:.6g}"))
    LOG.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
