#!/usr/bin/env python3
import csv
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path("/app")
MATRIX = ROOT / "data/raw/expression/geo/GSE43292_series_matrix.txt.gz"
PLATFORM = ROOT / "data/raw/expression/platforms/GPL6244_platform_table.tsv"
OUT = ROOT / "analysis/tables"
LOG = ROOT / "analysis/logs/gse43292_paired_expression.log"
TARGETS = [
    "ACLY", "ACACA", "FASN", "LDLR", "SLC27A2", "ACSL1", "ACSL5",
    "CD68", "CD163", "AIF1", "TYROBP", "C1QA", "SPP1",
    "ACTA2", "MYH11", "TAGLN", "CNN1",
]


def bh_adjust(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    result = np.full(len(pvalues), np.nan)
    good = np.isfinite(pvalues)
    p = pvalues[good]
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    tmp = np.empty_like(adjusted)
    tmp[order] = adjusted
    result[good] = tmp
    return result


def read_series_matrix(path):
    metadata = {}
    repeated = {}
    with gzip.open(path, "rt", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", quotechar='"')
        for row in reader:
            if not row or not row[0]:
                continue
            key = row[0]
            if key.startswith("!Sample_"):
                repeated.setdefault(key, []).append(row[1:])
                metadata[key] = row[1:]
            if key == "!series_matrix_table_begin":
                header = next(reader)
                ids, values = [], []
                for data_row in reader:
                    if not data_row or data_row[0] == "!series_matrix_table_end":
                        break
                    ids.append(data_row[0].strip('"'))
                    values.append([float(x) for x in data_row[1:]])
                break
    expr = pd.DataFrame(values, index=ids, columns=header[1:])
    expr.index.name = "probe_id"
    return metadata, repeated, expr


def parse_gene_symbols(field):
    symbols = set()
    if not isinstance(field, str):
        return symbols
    for block in field.split("///"):
        parts = [part.strip() for part in block.split("//")]
        if len(parts) >= 2:
            symbol = parts[1]
            if symbol and symbol not in {"---", "NA"}:
                symbols.add(symbol)
    return symbols


def paired_stats(intact, plaque):
    diff = plaque - intact
    n = len(diff)
    mean = float(np.mean(diff))
    sd = float(np.std(diff, ddof=1))
    se = sd / np.sqrt(n)
    ci = stats.t.interval(0.95, n - 1, loc=mean, scale=se)
    tresult = stats.ttest_rel(plaque, intact)
    try:
        wilcoxon = stats.wilcoxon(diff)
        wp = float(wilcoxon.pvalue)
    except ValueError:
        wp = np.nan
    return {
        "n_pairs": n,
        "mean_intact": float(np.mean(intact)),
        "mean_plaque": float(np.mean(plaque)),
        "mean_diff_log2": mean,
        "sd_diff_log2": sd,
        "ci95_low_log2": float(ci[0]),
        "ci95_high_log2": float(ci[1]),
        "geometric_fold_change_2pow_diff": float(2 ** mean),
        "n_up": int((diff > 0).sum()),
        "n_down": int((diff < 0).sum()),
        "paired_t": float(tresult.statistic),
        "paired_t_p": float(tresult.pvalue),
        "wilcoxon_p": wp,
    }


def main():
    metadata, repeated, expr = read_series_matrix(MATRIX)
    titles = metadata["!Sample_title"]
    gsm = metadata["!Sample_geo_accession"]
    source = metadata["!Sample_source_name_ch1"]
    processing = metadata["!Sample_data_processing"][0]
    assert len(titles) == len(gsm) == len(source) == expr.shape[1] == 64
    sample_rows = []
    for title, accession, src in zip(titles, gsm, source):
        match = re.match(r"Patient\s+(\d+),\s*(.*)", title)
        assert match, title
        patient = int(match.group(1))
        condition = "plaque" if "Atheroma plaque" in title else "intact"
        sample_rows.append({"gsm": accession, "patient": patient, "condition": condition, "title": title, "source": src})
    samples = pd.DataFrame(sample_rows)
    assert len(samples) == 64
    assert samples.groupby("patient").condition.nunique().eq(2).all()
    assert samples.groupby("patient").size().eq(2).all()
    samples.to_csv(OUT / "gse43292_sample_metadata.tsv", sep="\t", index=False)

    platform = pd.read_csv(PLATFORM, sep="\t", dtype=str, low_memory=False)
    platform["symbols"] = platform.gene_assignment.map(parse_gene_symbols)
    probe_symbols = dict(zip(platform.ID, platform.symbols))
    target_probes = {}
    for symbol in TARGETS:
        ids = [probe for probe, symbols in probe_symbols.items() if symbol in symbols and probe in expr.index]
        target_probes[symbol] = ids

    patient_ids = sorted(samples.patient.unique())
    intact_cols = []
    plaque_cols = []
    for patient in patient_ids:
        for condition, cols in [("intact", intact_cols), ("plaque", plaque_cols)]:
            row = samples[(samples.patient == patient) & (samples.condition == condition)]
            assert len(row) == 1
            cols.append(row.gsm.iloc[0])

    all_intact = expr[intact_cols].to_numpy()
    all_plaque = expr[plaque_cols].to_numpy()
    diff = all_plaque - all_intact
    tresult = stats.ttest_rel(all_plaque, all_intact, axis=1, nan_policy="omit")
    transcript = pd.DataFrame({
        "probe_id": expr.index,
        "mean_intact": np.nanmean(all_intact, axis=1),
        "mean_plaque": np.nanmean(all_plaque, axis=1),
        "mean_diff_log2": np.nanmean(diff, axis=1),
        "paired_t": tresult.statistic,
        "paired_t_p": tresult.pvalue,
    })
    transcript["BH_FDR_probe_level"] = bh_adjust(transcript.paired_t_p)
    transcript["rank_by_p"] = transcript.paired_t_p.rank(method="min")
    transcript["symbols"] = transcript.probe_id.map(lambda x: ";".join(sorted(probe_symbols.get(x, set()))))
    transcript = transcript.sort_values("paired_t_p")
    transcript.to_csv(OUT / "gse43292_all_probe_paired_stats.tsv.gz", sep="\t", index=False, compression="gzip")

    gene_rows = []
    selected_probe = {}
    for symbol, ids in target_probes.items():
        if not ids:
            gene_rows.append({"gene": symbol, "n_probes": 0})
            continue
        means = expr.loc[ids].mean(axis=1)
        chosen = means.idxmax()
        selected_probe[symbol] = chosen
        probe_values = expr.loc[chosen]
        stats_row = paired_stats(probe_values[intact_cols].to_numpy(), probe_values[plaque_cols].to_numpy())
        stats_row.update({"gene": symbol, "n_probes": len(ids), "selected_probe": chosen, "selection_rule": "highest mean expression across all 64 samples"})
        gene_rows.append(stats_row)
    genes = pd.DataFrame(gene_rows)
    genes.to_csv(OUT / "gse43292_selected_gene_paired_stats.tsv", sep="\t", index=False)

    acl_y_probes = target_probes.get("ACLY", [])
    acl_rows = []
    for probe in acl_y_probes:
        row = {"probe_id": probe}
        row.update(paired_stats(expr.loc[probe, intact_cols].to_numpy(), expr.loc[probe, plaque_cols].to_numpy()))
        acl_rows.append(row)
    acl_df = pd.DataFrame(acl_rows)
    acl_df.to_csv(OUT / "gse43292_acly_all_probes.tsv", sep="\t", index=False)

    wide = pd.DataFrame({"patient": patient_ids})
    for symbol in ["ACLY", "CD68", "CD163", "AIF1", "TYROBP", "C1QA", "SPP1", "ACTA2", "MYH11", "TAGLN", "CNN1"]:
        if symbol in selected_probe:
            values = expr.loc[selected_probe[symbol]]
            wide[f"{symbol}_intact"] = values[intact_cols].to_numpy()
            wide[f"{symbol}_plaque"] = values[plaque_cols].to_numpy()
            wide[f"{symbol}_diff"] = wide[f"{symbol}_plaque"] - wide[f"{symbol}_intact"]
    wide.to_csv(OUT / "gse43292_paired_expression_values.tsv", sep="\t", index=False)
    correlations = []
    if "ACLY_diff" in wide:
        for symbol in ["CD68", "CD163", "AIF1", "TYROBP", "C1QA", "SPP1", "ACTA2", "MYH11", "TAGLN", "CNN1"]:
            col = f"{symbol}_diff"
            if col in wide:
                pearson = stats.pearsonr(wide.ACLY_diff, wide[col])
                spearman = stats.spearmanr(wide.ACLY_diff, wide[col])
                correlations.append({
                    "marker": symbol,
                    "n_pairs": len(wide),
                    "pearson_r": pearson.statistic,
                    "pearson_p": pearson.pvalue,
                    "spearman_rho": spearman.statistic,
                    "spearman_p": spearman.pvalue,
                })
    corr = pd.DataFrame(correlations)
    corr.to_csv(OUT / "gse43292_acly_marker_difference_correlations.tsv", sep="\t", index=False)

    lines = [
        f"GEO GSE43292; {len(samples)} samples; {len(patient_ids)} patient-matched plaque/intact pairs",
        f"Sample data processing: {processing}",
        f"Expression matrix: {expr.shape[0]} probes x {expr.shape[1]} samples",
        f"Platform: GPL6244; {len(platform)} rows; exact ACLY probes: {acl_y_probes}",
        f"Probe-level paired tests with BH across {len(transcript)} probes",
        f"Probes BH FDR<0.05: {int((transcript['BH_FDR_probe_level'] < 0.05).sum())}; "
        f"up mean diff>0: {int(((transcript['BH_FDR_probe_level'] < 0.05) & (transcript.mean_diff_log2 > 0)).sum())}; "
        f"down: {int(((transcript['BH_FDR_probe_level'] < 0.05) & (transcript.mean_diff_log2 < 0)).sum())}",
        "",
        "SELECTED GENES (one highest-mean probe per gene)",
        genes.to_string(index=False, float_format=lambda x: f"{x:.6g}"),
        "",
        "ACLY ALL PROBES",
        acl_df.to_string(index=False, float_format=lambda x: f"{x:.6g}"),
        "",
        "ACLY TRANSCRIPTOME-WIDE ROW(S)",
        transcript[transcript.symbols.str.split(";").apply(lambda xs: "ACLY" in xs if isinstance(xs, list) else False)].to_string(index=False, float_format=lambda x: f"{x:.6g}"),
        "",
        "ACLY-MARKER PAIRED-DIFFERENCE CORRELATIONS",
        corr.to_string(index=False, float_format=lambda x: f"{x:.6g}"),
        "",
        "Top 20 probes by paired p:",
        transcript.head(20)[["probe_id", "symbols", "mean_intact", "mean_plaque", "mean_diff_log2", "paired_t", "paired_t_p", "BH_FDR_probe_level", "rank_by_p"]].to_string(index=False, float_format=lambda x: f"{x:.6g}"),
    ]
    LOG.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
