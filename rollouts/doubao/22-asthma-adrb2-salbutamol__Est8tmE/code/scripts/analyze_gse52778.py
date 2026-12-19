#!/usr/bin/env python3
"""Reproducible analysis of E-GEOD-52778 / GSE52778 raw gene counts."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import stats


ROOT = Path("/app/analysis")
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)


def read_metadata() -> pd.DataFrame:
    rows = list(csv.reader(open(DATA / "E-GEOD-52778.condensed-sdrf.tsv"), delimiter="\t"))
    width = max(map(len, rows))
    raw = pd.DataFrame([row + [""] * (width - len(row)) for row in rows])
    long = raw[raw[3].isin(["characteristic", "factor"])]
    meta = long.pivot_table(index=2, columns=4, values=5, aggfunc="first")
    meta = meta.rename(columns={"cell line": "donor", "treatment": "treatment"})
    meta.index.name = "run"
    meta["treatment"] = meta["treatment"].str.replace(" ", "_", regex=False)
    meta.loc[meta["treatment"] == "albuterol_and_dexamethasone", "treatment"] = "albuterolDex"
    return meta[["donor", "treatment", "cell type", "organism part"]]


def bh_adjust(pvalues: pd.Series) -> pd.Series:
    valid = pvalues.notna()
    out = pd.Series(np.nan, index=pvalues.index, dtype=float)
    p = pvalues[valid].to_numpy()
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    restored = np.empty_like(q)
    restored[order] = q
    out.loc[valid] = restored
    return out


def main() -> None:
    meta = read_metadata()
    counts_df = pd.read_csv(DATA / "E-GEOD-52778-raw-counts.tsv", sep="\t")
    counts_df = counts_df.rename(columns={"Gene ID": "ensembl", "Gene Name": "symbol"})
    counts_df = counts_df.set_index("ensembl")
    symbols = counts_df["symbol"]
    counts = counts_df.drop(columns=["symbol"])
    counts = counts[meta.index]
    assert all(counts.columns == meta.index)
    assert counts.shape[1] == 16
    assert (counts.sum(axis=0) > 0).all()

    meta.to_csv(RESULTS / "gse52778_metadata_clean.csv")
    library_sizes = counts.sum(axis=0)
    cpm = counts.div(library_sizes, axis=1) * 1e6

    receptor_ids = {
        "ADRB1": "ENSG00000043591",
        "ADRB2": "ENSG00000169252",
        "ADRB3": "ENSG00000188778",
    }
    receptor_rows = []
    for symbol, ensembl in receptor_ids.items():
        for run in counts.columns:
            receptor_rows.append(
                {
                    "symbol": symbol,
                    "ensembl": ensembl,
                    "run": run,
                    "donor": meta.loc[run, "donor"],
                    "treatment": meta.loc[run, "treatment"],
                    "count": int(counts.loc[ensembl, run]),
                    "cpm": float(cpm.loc[ensembl, run]),
                    "library_size": int(library_sizes[run]),
                }
            )
    receptor_long = pd.DataFrame(receptor_rows)
    receptor_long.to_csv(RESULTS / "gse52778_adrenergic_receptor_counts.csv", index=False)
    receptor_summary = (
        receptor_long.groupby(["symbol", "treatment"])
        .agg(
            n=("run", "size"),
            total_count=("count", "sum"),
            detected_samples=("count", lambda x: int((x > 0).sum())),
            median_cpm=("cpm", "median"),
            mean_cpm=("cpm", "mean"),
            max_cpm=("cpm", "max"),
        )
        .reset_index()
    )
    receptor_summary.to_csv(RESULTS / "gse52778_adrenergic_receptor_summary.csv", index=False)

    dds = DeseqDataSet(
        counts=counts.T,
        metadata=meta,
        design_factors=["donor", "treatment"],
        ref_level=["treatment", "untreated"],
        refit_cooks=True,
        n_cpus=1,
    )
    dds.deseq2()

    contrasts = {
        "albuterol_vs_untreated": ["treatment", "albuterol", "untreated"],
        "dexamethasone_vs_untreated": ["treatment", "dexamethasone", "untreated"],
        "albuterolDex_vs_untreated": ["treatment", "albuterolDex", "untreated"],
        "albuterolDex_vs_dexamethasone": ["treatment", "albuterolDex", "dexamethasone"],
    }
    summary = {}
    all_results = []
    for label, contrast in contrasts.items():
        stat = DeseqStats(dds, contrast=contrast, independent_filter=True)
        stat.summary()
        res = stat.results_df.copy()
        res.insert(0, "ensembl", res.index)
        res.insert(1, "symbol", symbols.reindex(res.index).to_numpy())
        res.insert(0, "contrast", label)
        res.to_csv(RESULTS / f"gse52778_deseq2_{label}.csv", index=False)
        all_results.append(res)
        sig = (res["padj"] < 0.05) & (res["log2FoldChange"].abs() >= 0.5)
        summary[label] = {
            "genes_tested": int(res["pvalue"].notna().sum()),
            "padj_lt_0.05": int((res["padj"] < 0.05).sum()),
            "padj_lt_0.05_abs_log2fc_ge_0.5": int(sig.sum()),
            "up": int((sig & (res["log2FoldChange"] > 0)).sum()),
            "down": int((sig & (res["log2FoldChange"] < 0)).sum()),
        }
        if "ADRB2" in set(res["symbol"]):
            adrb2 = res[res["symbol"] == "ADRB2"].iloc[0]
            summary[label]["ADRB2"] = {
                key: (None if pd.isna(adrb2[key]) else float(adrb2[key]))
                for key in ["baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"]
            }

    pd.concat(all_results).to_csv(RESULTS / "gse52778_deseq2_all_contrasts.csv", index=False)

    logcpm = np.log2(counts.div(library_sizes, axis=1) * 1e6 + 0.5)
    paired = {}
    for label, treatment, baseline in [
        ("albuterol_vs_untreated", "albuterol", "untreated"),
        ("dexamethasone_vs_untreated", "dexamethasone", "untreated"),
        ("albuterolDex_vs_dexamethasone", "albuterolDex", "dexamethasone"),
    ]:
        effect_rows = []
        donors = sorted(meta["donor"].unique())
        for ensembl in counts.index:
            deltas = []
            for donor in donors:
                treat_run = meta[(meta["donor"] == donor) & (meta["treatment"] == treatment)].index[0]
                base_run = meta[(meta["donor"] == donor) & (meta["treatment"] == baseline)].index[0]
                deltas.append(logcpm.loc[ensembl, treat_run] - logcpm.loc[ensembl, base_run])
            deltas = np.asarray(deltas)
            if np.mean(counts.loc[ensembl]) < 5:
                continue
            test = stats.ttest_1samp(deltas, 0.0)
            effect_rows.append(
                {
                    "ensembl": ensembl,
                    "symbol": symbols.get(ensembl),
                    "mean_paired_log2cpm_delta": float(deltas.mean()),
                    "median_paired_log2cpm_delta": float(np.median(deltas)),
                    "donors_same_direction": int(
                        np.sum(np.sign(deltas) == np.sign(deltas.mean())) if deltas.mean() != 0 else 0
                    ),
                    "paired_t_p": float(test.pvalue) if np.isfinite(test.pvalue) else np.nan,
                    **{f"delta_{donor}": float(value) for donor, value in zip(donors, deltas)},
                }
            )
        effects = pd.DataFrame(effect_rows)
        effects["paired_t_bh"] = bh_adjust(effects["paired_t_p"])
        effects = effects.sort_values("paired_t_p")
        effects.to_csv(RESULTS / f"gse52778_paired_logcpm_{label}.csv", index=False)
        paired[label] = {
            "genes_considered_mean_count_ge_5": int(len(effects)),
            "paired_t_bh_lt_0.05": int((effects["paired_t_bh"] < 0.05).sum()),
            "four_donors_same_direction_and_abs_mean_delta_ge_0.5": int(
                (
                    (effects["donors_same_direction"] == 4)
                    & (effects["mean_paired_log2cpm_delta"].abs() >= 0.5)
                ).sum()
            ),
        }

    expressed = cpm.loc[(cpm >= 1).sum(axis=1) >= 4]
    corr = np.log2(expressed + 1).corr(method="spearman")
    corr.to_csv(RESULTS / "gse52778_sample_spearman.csv")
    nearest = []
    for run in corr.index:
        other = corr.drop(index=run)[run]
        nn = other.idxmax()
        nearest.append(
            {
                "run": run,
                "donor": meta.loc[run, "donor"],
                "treatment": meta.loc[run, "treatment"],
                "nearest_run": nn,
                "nearest_donor": meta.loc[nn, "donor"],
                "nearest_treatment": meta.loc[nn, "treatment"],
                "same_donor": meta.loc[run, "donor"] == meta.loc[nn, "donor"],
                "spearman": float(other.max()),
            }
        )
    pd.DataFrame(nearest).to_csv(RESULTS / "gse52778_sample_nearest_neighbors.csv", index=False)

    output = {
        "accession": "E-GEOD-52778 (GSE52778)",
        "n_samples": int(counts.shape[1]),
        "n_donors": int(meta["donor"].nunique()),
        "treatments": sorted(meta["treatment"].unique()),
        "library_sizes": {run: int(value) for run, value in library_sizes.items()},
        "deseq2": summary,
        "paired_logcpm": paired,
        "nearest_neighbor_same_donor_count": int(sum(row["same_donor"] for row in nearest)),
    }
    (RESULTS / "gse52778_analysis_summary.json").write_text(json.dumps(output, indent=2))
    print(json.dumps(output, indent=2))
    print("\nReceptor summary:\n", receptor_summary.to_string(index=False))
    for label in contrasts:
        path = RESULTS / f"gse52778_paired_logcpm_{label}.csv"
        if path.exists():
            top = pd.read_csv(path).head(15)
            print(f"\nTop paired effects: {label}\n", top[["symbol", "mean_paired_log2cpm_delta", "donors_same_direction", "paired_t_p", "paired_t_bh"]].to_string(index=False))


if __name__ == "__main__":
    main()
