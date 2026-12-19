#!/usr/bin/env python3
import csv
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


sys.path.insert(0, "/app/analysis/scripts")
from analyze_gse43292 import bh_adjust, read_series_matrix  # noqa: E402

ROOT = Path("/app")
MATRIX = ROOT / "data/raw/expression/geo/GSE28829_series_matrix.txt.gz"
ANNOT = ROOT / "data/raw/expression/platforms/GPL570.annot.gz"
OUT = ROOT / "analysis/tables"
LOG = ROOT / "analysis/logs/gse28829_plaque_progression.log"
TARGETS = ["ACLY", "ACACA", "FASN", "LDLR", "SLC27A2", "ACSL1", "ACSL5", "CD68", "CD163", "AIF1", "TYROBP", "C1QA", "SPP1", "ACTA2", "MYH11", "TAGLN", "CNN1"]


def read_gpl570(path):
    records = []
    with gzip.open(path, "rt", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", quotechar='"')
        header = None
        for row in reader:
            if not row:
                continue
            if row[0] == "!platform_table_begin":
                header = next(reader)
                break
        assert header and "ID" in header and "Gene symbol" in header
        idx_id = header.index("ID")
        idx_symbol = header.index("Gene symbol")
        for row in reader:
            if not row or row[0].startswith("!platform_table_end"):
                break
            if len(row) <= max(idx_id, idx_symbol):
                continue
            symbols = {x.strip() for x in row[idx_symbol].split("///") if x.strip()}
            records.append({"probe_id": row[idx_id], "symbols": ";".join(sorted(symbols))})
    mapping = pd.DataFrame(records)
    mapping.to_csv(OUT / "gpl570_probe_gene_symbols.tsv", sep="\t", index=False)
    return {r.probe_id: set(r.symbols.split(";")) if r.symbols else set() for r in mapping.itertuples()}


def welch_stats(early, advanced):
    n0, n1 = len(early), len(advanced)
    v0, v1 = np.var(early, ddof=1), np.var(advanced, ddof=1)
    mean0, mean1 = np.mean(early), np.mean(advanced)
    diff = mean1 - mean0
    se = np.sqrt(v1 / n1 + v0 / n0)
    df = (v1 / n1 + v0 / n0) ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v0 / n0) ** 2 / (n0 - 1))
    tstat, pvalue = stats.ttest_ind(advanced, early, equal_var=False)
    ci = stats.t.interval(0.95, df, loc=diff, scale=se)
    mannwhitney = stats.mannwhitneyu(advanced, early, alternative="two-sided")
    return {
        "n_early": n0,
        "n_advanced": n1,
        "mean_early": float(mean0),
        "mean_advanced": float(mean1),
        "mean_advanced_minus_early_log2": float(diff),
        "se_diff": float(se),
        "welch_df": float(df),
        "ci95_low_log2": float(ci[0]),
        "ci95_high_log2": float(ci[1]),
        "geometric_fold_change_2pow_diff": float(2 ** diff),
        "welch_t": float(tstat),
        "welch_p": float(pvalue),
        "mannwhitney_p": float(mannwhitney.pvalue),
    }


def main():
    metadata, repeated, expr = read_series_matrix(MATRIX)
    titles = metadata["!Sample_title"]
    gsms = metadata["!Sample_geo_accession"]
    assert len(titles) == len(gsms) == expr.shape[1]
    conditions = []
    for title in titles:
        low = title.lower()
        if "advanced" in low:
            conditions.append("advanced")
        elif "early" in low:
            conditions.append("early")
        else:
            raise ValueError(title)
    samples = pd.DataFrame({"gsm": gsms, "title": titles, "condition": conditions})
    samples.to_csv(OUT / "gse28829_sample_metadata.tsv", sep="\t", index=False)
    early_cols = samples.loc[samples.condition == "early", "gsm"].tolist()
    advanced_cols = samples.loc[samples.condition == "advanced", "gsm"].tolist()
    probe_symbols = read_gpl570(ANNOT)

    early = expr[early_cols].to_numpy()
    advanced = expr[advanced_cols].to_numpy()
    tresult = stats.ttest_ind(advanced, early, axis=1, equal_var=False, nan_policy="omit")
    transcript = pd.DataFrame({
        "probe_id": expr.index,
        "mean_early": np.nanmean(early, axis=1),
        "mean_advanced": np.nanmean(advanced, axis=1),
        "mean_advanced_minus_early_log2": np.nanmean(advanced, axis=1) - np.nanmean(early, axis=1),
        "welch_t": tresult.statistic,
        "welch_p": tresult.pvalue,
    })
    transcript["BH_FDR_probe_level"] = bh_adjust(transcript.welch_p)
    transcript["rank_by_p"] = transcript.welch_p.rank(method="min")
    transcript["symbols"] = transcript.probe_id.map(lambda x: ";".join(sorted(probe_symbols.get(x, set()))))
    transcript = transcript.sort_values("welch_p")
    transcript.to_csv(OUT / "gse28829_all_probe_stats.tsv.gz", sep="\t", index=False, compression="gzip")

    rows = []
    selected = {}
    for symbol in TARGETS:
        ids = [p for p, syms in probe_symbols.items() if symbol in syms and p in expr.index]
        if not ids:
            rows.append({"gene": symbol, "n_probes": 0})
            continue
        chosen = expr.loc[ids].mean(axis=1).idxmax()
        selected[symbol] = chosen
        row = welch_stats(expr.loc[chosen, early_cols].to_numpy(), expr.loc[chosen, advanced_cols].to_numpy())
        row.update({"gene": symbol, "n_probes": len(ids), "selected_probe": chosen})
        rows.append(row)
    genes = pd.DataFrame(rows)
    genes.to_csv(OUT / "gse28829_selected_gene_stats.tsv", sep="\t", index=False)

    acl_ids = [p for p, syms in probe_symbols.items() if "ACLY" in syms and p in expr.index]
    acl_rows = []
    for probe in acl_ids:
        row = {"probe_id": probe}
        row.update(welch_stats(expr.loc[probe, early_cols].to_numpy(), expr.loc[probe, advanced_cols].to_numpy()))
        acl_rows.append(row)
    acl = pd.DataFrame(acl_rows)
    acl.to_csv(OUT / "gse28829_acly_all_probes.tsv", sep="\t", index=False)

    processing = metadata["!Sample_data_processing"][0]
    lines = [
        f"GEO GSE28829: {len(early_cols)} early and {len(advanced_cols)} advanced carotid plaque samples (unpaired)",
        f"Processing: {processing}",
        f"Matrix: {expr.shape[0]} probes x {expr.shape[1]} samples; GPL570 mapping rows: {len(probe_symbols)}",
        f"ACLY probes: {acl_ids}",
        f"Probe-level Welch tests and BH across {len(transcript)} probes; FDR<0.05 probes: {int((transcript['BH_FDR_probe_level'] < 0.05).sum())}",
        "",
        "SELECTED GENES (highest-mean probe per gene)",
        genes.to_string(index=False, float_format=lambda x: f"{x:.6g}"),
        "",
        "ACLY ALL PROBES",
        acl.to_string(index=False, float_format=lambda x: f"{x:.6g}"),
        "",
        "ACLY TRANSCRIPTOME-WIDE ROWS",
        transcript[transcript.symbols.str.split(";").apply(lambda xs: "ACLY" in xs if isinstance(xs, list) else False)].to_string(index=False, float_format=lambda x: f"{x:.6g}"),
    ]
    LOG.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
