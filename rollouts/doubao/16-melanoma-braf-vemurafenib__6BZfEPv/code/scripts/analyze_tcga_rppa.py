#!/usr/bin/env python3
"""Analyze TCGA-SKCM RPPA phospho-MEK/ERK measurements by MAPK genotype."""

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "gdc_skcm" / "rppa"
OUT = ROOT / "analysis" / "tables"

MARKERS = {
    "pERK_MAPK_pT202Y204": "MAPK_pT202Y204",
    "pMEK1_pS217S221": "MEK1_pS217S221",
    "total_MAPK_p44_42": "p44-42-MAPK",
    "ERK2_total": "ERK2",
    "pAKT_pS473_negative_pathway_control": "AKT_pS473",
    "BRAF_total": "BRAF",
}


def welch(x: np.ndarray, y: np.ndarray) -> dict:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    if len(x) < 3 or len(y) < 3:
        return {"n_x": len(x), "n_y": len(y)}
    difference = x.mean() - y.mean()
    nx, ny = len(x), len(y)
    vx, vy = x.var(ddof=1), y.var(ddof=1)
    se = np.sqrt(vx / nx + vy / ny)
    df = (vx / nx + vy / ny) ** 2 / ((vx / nx) ** 2 / (nx - 1) + (vy / ny) ** 2 / (ny - 1))
    critical = stats.t.ppf(0.975, df)
    tstat, pvalue = stats.ttest_ind(x, y, equal_var=False)
    return {
        "n_x": nx,
        "n_y": ny,
        "mean_x": float(x.mean()),
        "mean_y": float(y.mean()),
        "median_x": float(np.median(x)),
        "median_y": float(np.median(y)),
        "difference_x_minus_y": float(difference),
        "ci95_low": float(difference - critical * se),
        "ci95_high": float(difference + critical * se),
        "welch_p": float(pvalue),
    }


def main() -> None:
    records = []
    target_agid = {}
    for path in sorted(RAW.glob("TCGA-*_RPPA_data.tsv")):
        match = re.match(r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-(\d{2}[A-Z])", path.name)
        if not match:
            raise RuntimeError(f"Unrecognized RPPA filename: {path.name}")
        case, sample = match.group(1), match.group(0).split("_")[0]
        frame = pd.read_csv(path, sep="\t", usecols=["AGID", "peptide_target", "protein_expression"])
        for target in MARKERS.values():
            rows = frame.loc[frame["peptide_target"].eq(target)]
            if len(rows) != 1:
                continue
            agid = rows.iloc[0]["AGID"]
            target_agid.setdefault(target, set()).add(agid)
            records.append(
                {
                    "case_submitter_id": case,
                    "sample_barcode": sample,
                    "target": target,
                    "AGID": agid,
                    "protein_expression": pd.to_numeric(rows.iloc[0]["protein_expression"], errors="coerce"),
                }
            )
    long = pd.DataFrame(records)
    long.to_csv(OUT / "tcga_rppa_selected_long.tsv", sep="\t", index=False)

    # Average replicate aliquots/samples within a case to keep one observation per tumor case.
    case_marker = long.groupby(["case_submitter_id", "target"], as_index=False)["protein_expression"].mean()
    wide = case_marker.pivot(index="case_submitter_id", columns="target", values="protein_expression")
    wide = wide.rename(columns={v: k for k, v in MARKERS.items()})
    wide.to_csv(OUT / "tcga_rppa_case_matrix.tsv", sep="\t")

    genotypes = pd.read_csv(OUT / "tcga_case_MAPK_genotypes.tsv", sep="\t").set_index("case_submitter_id")
    data = wide.join(genotypes, how="inner")
    data["BRAF_WT"] = ~data["BRAF_V600E"] & ~data["BRAF_other_only"]
    data["triple_WT_no_BRAF_NRAS_KRAS_HRAS_NF1"] = (
        ~data["BRAF_V600E"]
        & ~data["BRAF_other_only"]
        & ~data["NRAS_hotspot"]
        & ~data["KRAS_hotspot"]
        & ~data["HRAS_hotspot"]
        & ~data["NF1_LoF"]
    )

    comparisons = {}
    for marker in MARKERS:
        if marker not in data:
            continue
        x = data.loc[data["BRAF_V600E"], marker]
        comparisons[marker] = {
            "V600E_vs_BRAF_WT": welch(x, data.loc[data["BRAF_WT"], marker]),
            "V600E_vs_NRAS_hotspot": welch(x, data.loc[data["NRAS_hotspot"] & ~data["BRAF_V600E"], marker]),
            "V600E_vs_triple_WT": welch(x, data.loc[data["triple_WT_no_BRAF_NRAS_KRAS_HRAS_NF1"], marker]),
        }
    result = {
        "files_used": len(list(RAW.glob("TCGA-*_RPPA_data.tsv"))),
        "cases_with_selected_markers": int(len(data)),
        "target_AGIDs": {k: sorted(v) for k, v in target_agid.items()},
        "group_counts": {
            "V600E": int(data["BRAF_V600E"].sum()),
            "BRAF_WT": int(data["BRAF_WT"].sum()),
            "NRAS_hotspot_not_V600E": int((data["NRAS_hotspot"] & ~data["BRAF_V600E"]).sum()),
            "triple_WT": int(data["triple_WT_no_BRAF_NRAS_KRAS_HRAS_NF1"].sum()),
        },
        "comparisons": comparisons,
    }
    with (OUT / "tcga_rppa_results.json").open("w") as handle:
        json.dump(result, handle, indent=2)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
