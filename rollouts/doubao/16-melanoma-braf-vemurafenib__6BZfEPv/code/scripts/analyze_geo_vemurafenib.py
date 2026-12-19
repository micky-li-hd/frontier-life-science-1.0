#!/usr/bin/env python3
"""Reanalyze two GEO HuGene 1.0 ST experiments with vemurafenib/PLX4032."""

import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "analysis" / "tables"

ERK_CORE = ["DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5"]
ERK_SECONDARY = ["FOSL1", "EGR1", "CCND1"]


def read_geo_table(path: Path, begin_marker: str, end_marker: str | None = None) -> pd.DataFrame:
    with path.open() as handle:
        lines = handle.readlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(begin_marker))
    text = "".join(lines[start + 1 :])
    if end_marker:
        text = text.split(end_marker)[0]
    return pd.read_csv(io.StringIO(text), sep="\t", low_memory=False)


def sample_titles(path: Path) -> list[str]:
    with path.open() as handle:
        for line in handle:
            if line.startswith("!Sample_title"):
                return csv_reader([line])
    raise RuntimeError("No sample title line")


def csv_reader(lines):
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t", header=None).iloc[0, 1:].tolist()


def bh_adjust(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    result = np.full_like(pvalues, np.nan)
    valid = np.isfinite(pvalues)
    p = pvalues[valid]
    order = np.argsort(p)
    adjusted = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    restored = np.empty_like(adjusted)
    restored[order] = np.minimum(adjusted, 1.0)
    result[valid] = restored
    return result


def analyze_dataset(accession: str, control_pattern: str, treated_pattern: str, paired: bool):
    matrix_path = RAW / f"geo_{accession}_series_matrix.txt"
    expression = read_geo_table(
        matrix_path, "!series_matrix_table_begin", "!series_matrix_table_end"
    ).rename(columns={"ID_REF": "ID"})
    expression["ID"] = expression["ID"].astype(str)
    titles = sample_titles(matrix_path)
    sample_columns = expression.columns[1:].tolist()
    if len(titles) != len(sample_columns):
        raise RuntimeError(f"{accession}: title/sample mismatch {len(titles)} vs {len(sample_columns)}")

    control = [sample for sample, title in zip(sample_columns, titles) if control_pattern.lower() in title.lower()]
    treated = [sample for sample, title in zip(sample_columns, titles) if treated_pattern.lower() in title.lower()]
    if not control or not treated:
        raise RuntimeError(f"{accession}: no groups: {titles}")

    return expression, titles, control, treated, sample_columns


def main() -> None:
    annotation_path = RAW / "geo_GPL6244.annot.gz"
    # gzip is handled by pandas through a decompressed temporary text stream.
    import gzip

    with gzip.open(annotation_path, "rt") as handle:
        lines = handle.readlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("!platform_table_begin"))
    annotation = pd.read_csv(io.StringIO("".join(lines[start + 1 :])), sep="\t", low_memory=False)
    annotation["ID"] = annotation["ID"].astype(str)
    annotation = annotation[["ID", "Gene symbol"]]

    specs = [
        ("GSE42872", "Control", "Vemurafenib", True),
        ("GSE50649", "shSCR_DMSO", "shSCR_PLX4032", True),
    ]
    all_results = {}
    for accession, control_pattern, treated_pattern, paired in specs:
        expression, titles, control, treated, sample_columns = analyze_dataset(
            accession, control_pattern, treated_pattern, paired
        )
        data = expression.merge(annotation, on="ID", how="left")
        values = data[control + treated].apply(pd.to_numeric, errors="coerce")
        control_values = data[control].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        treated_values = data[treated].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)

        if paired and len(control) == len(treated):
            differences = treated_values - control_values
            mean_difference = np.nanmean(differences, axis=1)
            tstat, pvalue = stats.ttest_rel(treated_values, control_values, axis=1, nan_policy="omit")
            test = "paired t-test by replicate suffix/order"
        else:
            mean_difference = np.nanmean(treated_values, axis=1) - np.nanmean(control_values, axis=1)
            tstat, pvalue = stats.ttest_ind(treated_values, control_values, axis=1, equal_var=False, nan_policy="omit")
            test = "Welch t-test"
        qvalue = bh_adjust(pvalue)

        long_rows = []
        for index, row in data.iterrows():
            symbols = [s.strip() for s in str(row["Gene symbol"]).split("///") if s.strip()]
            if len(symbols) != 1:
                continue
            long_rows.append(
                {
                    "ID": row["ID"],
                    "gene": symbols[0],
                    "mean_control": float(np.nanmean(control_values[index])),
                    "mean_treated": float(np.nanmean(treated_values[index])),
                    "log2_fold_change_treated_minus_control": float(mean_difference[index]),
                    "t": float(tstat[index]) if np.isfinite(tstat[index]) else np.nan,
                    "p": float(pvalue[index]) if np.isfinite(pvalue[index]) else np.nan,
                    "BH_q_all_probes": float(qvalue[index]) if np.isfinite(qvalue[index]) else np.nan,
                }
            )
        probe_results = pd.DataFrame(long_rows)
        probe_results = probe_results.sort_values("p", na_position="last").reset_index(drop=True)
        probe_results["rank_by_p"] = np.arange(1, len(probe_results) + 1)
        probe_results.to_csv(OUT / f"{accession}_vemurafenib_probe_tests.tsv", sep="\t", index=False)

        # One probe per selected gene (all selected genes have one annotated probe here).
        gene_rows = []
        for gene in ERK_CORE + ERK_SECONDARY + ["BRAF", "MAP2K1", "MAPK1"]:
            matches = probe_results.loc[probe_results["gene"].eq(gene)]
            for _, row in matches.iterrows():
                gene_rows.append(row.to_dict())
        gene_table = pd.DataFrame(gene_rows)
        gene_table.to_csv(OUT / f"{accession}_selected_gene_effects.tsv", sep="\t", index=False)

        # Build a sample-level core score from z-standardized genes across the analyzed samples.
        core = gene_table.loc[gene_table["gene"].isin(ERK_CORE)]
        sample_score_rows = []
        for sample, title in zip(control + treated, [titles[sample_columns.index(s)] for s in control + treated]):
            gene_values = []
            for probe_id in core["ID"]:
                probe_row = data.loc[data["ID"].eq(probe_id)].iloc[0]
                gene_values.append(float(probe_row[sample]))
            sample_score_rows.append({"sample": sample, "title": title, "group": "control" if sample in control else "treated", "core_mean_log2": np.mean(gene_values)})
        scores = pd.DataFrame(sample_score_rows)
        x = scores.loc[scores["group"].eq("control"), "core_mean_log2"].to_numpy()
        y = scores.loc[scores["group"].eq("treated"), "core_mean_log2"].to_numpy()
        if len(x) == len(y):
            score_t, score_p = stats.ttest_rel(y, x)
        else:
            score_t, score_p = stats.ttest_ind(y, x, equal_var=False)
        scores.to_csv(OUT / f"{accession}_ERK_core_sample_scores.tsv", sep="\t", index=False)

        finite_q = qvalue[np.isfinite(qvalue)]
        result = {
            "platform": "Affymetrix HuGene 1.0 ST (GPL6244); GEO series-matrix RMA log2 values",
            "control_samples": control,
            "treated_samples": treated,
            "sample_titles": {s: titles[sample_columns.index(s)] for s in control + treated},
            "test": test,
            "probes_tested": int(len(pvalue)),
            "probes_with_finite_p": int(np.isfinite(pvalue).sum()),
            "probes_BH_q_lt_0.05": int((finite_q < 0.05).sum()),
            "ERK_core_genes": ERK_CORE,
            "ERK_core_score_control_mean": float(x.mean()),
            "ERK_core_score_treated_mean": float(y.mean()),
            "ERK_core_score_change": float(y.mean() - x.mean()),
            "ERK_core_score_p": float(score_p),
            "selected_genes": gene_table[["gene", "log2_fold_change_treated_minus_control", "p", "BH_q_all_probes", "rank_by_p"]].to_dict("records"),
        }
        all_results[accession] = result
        print(json.dumps({accession: result}, indent=2), flush=True)

    with (OUT / "geo_vemurafenib_results.json").open("w") as handle:
        json.dump(all_results, handle, indent=2)


if __name__ == "__main__":
    main()
