#!/usr/bin/env python3
"""Summarize TCGA-SKCM STAR TPM values and prespecified ERK-output genes."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "gdc_skcm"
OUT = ROOT / "analysis" / "tables"

ERK_CORE = ["DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5"]
ERK_SECONDARY = ["FOSL1", "EGR1", "CCND1"]
IMMUNE_GENES = ["PTPRC", "CD3D", "CD3E", "CD8A", "CD19", "MS4A1", "CD68"]


def bh_adjust(pvalues: np.ndarray) -> np.ndarray:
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


def welch(x, y) -> dict:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    if len(x) < 3 or len(y) < 3:
        return {"n_x": len(x), "n_y": len(y)}
    nx, ny = len(x), len(y)
    vx, vy = x.var(ddof=1), y.var(ddof=1)
    difference = x.mean() - y.mean()
    se = np.sqrt(vx / nx + vy / ny)
    df = (vx / nx + vy / ny) ** 2 / ((vx / nx) ** 2 / (nx - 1) + (vy / ny) ** 2 / (ny - 1))
    critical = stats.t.ppf(0.975, df)
    tstat, pvalue = stats.ttest_ind(x, y, equal_var=False)
    return {
        "n_x": nx,
        "n_y": ny,
        "mean_x": float(x.mean()),
        "mean_y": float(y.mean()),
        "difference_x_minus_y": float(difference),
        "ci95_low": float(difference - critical * se),
        "ci95_high": float(difference + critical * se),
        "welch_p": float(pvalue),
    }


def main() -> None:
    hits = json.loads((RAW / "rna_files_expanded.json").read_text())["data"]["hits"]
    metadata = []
    for hit in hits:
        case = hit["cases"][0]["submitter_id"]
        samples = hit["cases"][0].get("samples", [])
        sample = samples[0] if samples else {}
        sample_type = sample.get("sample_type", "")
        if "Normal" in sample_type:
            priority = 9
        elif "Metastatic" in sample_type:
            priority = 0
        elif "Primary" in sample_type:
            priority = 1
        else:
            priority = 2
        metadata.append(
            {
                "file_id": hit["file_id"],
                "file_name": hit["file_name"],
                "case_submitter_id": case,
                "sample_submitter_id": sample.get("submitter_id", ""),
                "sample_type": sample_type,
                "priority": priority,
            }
        )
    metadata = pd.DataFrame(metadata).sort_values(["case_submitter_id", "priority", "file_id"])
    selected_metadata = metadata.drop_duplicates("case_submitter_id", keep="first").copy()
    selected_metadata = selected_metadata.loc[selected_metadata["priority"] < 9].reset_index(drop=True)
    selected_metadata.to_csv(OUT / "tcga_rna_selected_samples.tsv", sep="\t", index=False)

    tpm_columns = []
    gene_ids = None
    gene_symbols = None
    for index, row in selected_metadata.iterrows():
        path = RAW / "rna" / row["file_name"]
        frame = pd.read_csv(
            path,
            sep="\t",
            comment="#",
            usecols=["gene_id", "gene_name", "gene_type", "tpm_unstranded"],
            low_memory=False,
        )
        frame = frame.loc[frame["gene_type"].eq("protein_coding")].reset_index(drop=True)
        if gene_ids is None:
            gene_ids = frame["gene_id"].to_numpy()
            gene_symbols = frame["gene_name"].to_numpy()
        elif not np.array_equal(gene_ids, frame["gene_id"].to_numpy()):
            raise RuntimeError(f"Gene order differs in {path}")
        tpm_columns.append(pd.to_numeric(frame["tpm_unstranded"], errors="coerce").to_numpy(dtype=float))
        if (index + 1) % 50 == 0 or index + 1 == len(selected_metadata):
            print(f"read {index + 1}/{len(selected_metadata)}", flush=True)

    tpm = np.column_stack(tpm_columns)
    log_tpm = np.log2(tpm + 1.0)
    expression = pd.DataFrame(log_tpm, index=gene_ids, columns=selected_metadata["case_submitter_id"])
    symbol_by_id = pd.Series(gene_symbols, index=gene_ids)
    mean_tpm = pd.DataFrame(tpm, index=gene_ids).mean(axis=1)

    # One Ensembl row per symbol: choose the highest-abundance row to avoid ambiguous duplicates.
    symbol_to_id = {}
    for symbol in set(ERK_CORE + ERK_SECONDARY + IMMUNE_GENES + ["BRAF", "NRAS", "NF1", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3"]):
        ids = symbol_by_id.index[symbol_by_id.eq(symbol)].tolist()
        if ids:
            symbol_to_id[symbol] = max(ids, key=lambda gene_id: mean_tpm.loc[gene_id])

    case_table = pd.DataFrame(index=expression.columns)
    for symbol, gene_id in symbol_to_id.items():
        case_table[symbol] = expression.loc[gene_id]

    for score_name, genes in [("ERK_core_z", ERK_CORE), ("ERK_extended_z", ERK_CORE + ERK_SECONDARY)]:
        available = [g for g in genes if g in case_table]
        z = (case_table[available] - case_table[available].mean()) / case_table[available].std(ddof=1)
        case_table[score_name] = z.mean(axis=1)
    immune_available = [g for g in IMMUNE_GENES if g in case_table]
    immune_z = (case_table[immune_available] - case_table[immune_available].mean()) / case_table[immune_available].std(ddof=1)
    case_table["immune_leukocyte_z"] = immune_z.mean(axis=1)
    case_table.index.name = "case_submitter_id"

    genotypes = pd.read_csv(OUT / "tcga_case_MAPK_genotypes.tsv", sep="\t").set_index("case_submitter_id")
    data = case_table.join(genotypes, how="inner")
    data["BRAF_WT"] = ~data["BRAF_V600E"] & ~data["BRAF_other_only"]
    data["triple_WT"] = (
        data["BRAF_WT"]
        & ~data["NRAS_hotspot"]
        & ~data["KRAS_hotspot"]
        & ~data["HRAS_hotspot"]
        & ~data["NF1_LoF"]
    )
    sample_types = selected_metadata.set_index("case_submitter_id")["sample_type"]
    data["metastatic_sample"] = sample_types.reindex(data.index).str.contains("Metastatic", na=False).astype(int)
    data.to_csv(OUT / "tcga_rna_mapk_scores.tsv", sep="\t")

    comparisons = {}
    for score in ["ERK_core_z", "ERK_extended_z"]:
        comparisons[score] = {
            "V600E_vs_BRAF_WT": welch(data.loc[data["BRAF_V600E"], score], data.loc[data["BRAF_WT"], score]),
            "V600E_vs_NRAS_hotspot": welch(
                data.loc[data["BRAF_V600E"], score],
                data.loc[data["NRAS_hotspot"] & ~data["BRAF_V600E"], score],
            ),
            "V600E_vs_triple_WT": welch(data.loc[data["BRAF_V600E"], score], data.loc[data["triple_WT"], score]),
        }

    individual = []
    for gene in ERK_CORE + ERK_SECONDARY:
        if gene not in data:
            continue
        row = {"gene": gene}
        row.update(welch(data.loc[data["BRAF_V600E"], gene], data.loc[data["triple_WT"], gene]))
        individual.append(row)
    individual = pd.DataFrame(individual)
    individual["BH_q_within_ERK_panel"] = bh_adjust(individual["welch_p"].to_numpy())
    individual.to_csv(OUT / "tcga_rna_ERK_gene_comparisons.tsv", sep="\t", index=False)

    model_vars = [
        "BRAF_V600E",
        "BRAF_other_only",
        "NRAS_hotspot",
        "KRAS_hotspot",
        "HRAS_hotspot",
        "NF1_LoF",
        "metastatic_sample",
        "immune_leukocyte_z",
    ]
    regression_data = data[["ERK_core_z"] + model_vars].dropna().astype(float)
    design = sm.add_constant(regression_data[model_vars])
    model = sm.OLS(regression_data["ERK_core_z"], design).fit(cov_type="HC3")
    regression = {
        "n": int(len(regression_data)),
        "r_squared": float(model.rsquared),
        "coefficients": {
            term: {
                "beta": float(model.params[term]),
                "robust_se": float(model.bse[term]),
                "ci95_low": float(model.conf_int().loc[term, 0]),
                "ci95_high": float(model.conf_int().loc[term, 1]),
                "p": float(model.pvalues[term]),
            }
            for term in model.params.index
        },
    }

    rppa = pd.read_csv(OUT / "tcga_rppa_case_matrix.tsv", sep="\t").set_index("case_submitter_id")
    matched = data.join(rppa, how="inner")
    correlations = {}
    for phospho in ["pERK_MAPK_pT202Y204", "pMEK1_pS217S221"]:
        if phospho not in matched:
            continue
        for method in ["pearson", "spearman"]:
            subset = matched[["ERK_core_z", phospho]].dropna()
            if method == "pearson":
                result = stats.pearsonr(subset["ERK_core_z"], subset[phospho])
                correlations[f"ERK_core_vs_{phospho}_{method}"] = {
                    "n": int(len(subset)),
                    "r": float(result.statistic),
                    "p": float(result.pvalue),
                }
            else:
                result = stats.spearmanr(subset["ERK_core_z"], subset[phospho])
                correlations[f"ERK_core_vs_{phospho}_{method}"] = {
                    "n": int(len(subset)),
                    "rho": float(result.statistic),
                    "p": float(result.pvalue),
                }

    result = {
        "files_discovered": int(len(hits)),
        "tumor_samples_selected": int(len(selected_metadata)),
        "sample_type_counts": selected_metadata["sample_type"].value_counts().to_dict(),
        "cases_matched_to_genotypes": int(len(data)),
        "group_counts": {
            "BRAF_V600E": int(data["BRAF_V600E"].sum()),
            "BRAF_WT": int(data["BRAF_WT"].sum()),
            "NRAS_hotspot_not_V600E": int((data["NRAS_hotspot"] & ~data["BRAF_V600E"]).sum()),
            "triple_WT": int(data["triple_WT"].sum()),
        },
        "genes_used": {"core": [g for g in ERK_CORE if g in data], "secondary": [g for g in ERK_SECONDARY if g in data], "immune": immune_available},
        "comparisons": comparisons,
        "adjusted_OLS": regression,
        "RNA_RPPA_correlations": correlations,
    }
    with (OUT / "tcga_rna_results.json").open("w") as handle:
        json.dump(result, handle, indent=2)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
