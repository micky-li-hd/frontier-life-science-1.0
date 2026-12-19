#!/usr/bin/env python3
import gzip
import glob
import io
import json
import os
import re

import numpy as np
import pandas as pd
from scipy.io import mmread

RAW = "analysis/raw/GSE261706"
OUT = "analysis/processed"
PANEL = sorted(set([
    "HRH1", "HRH2", "HRH3", "HRH4", "HDC",
    "PECAM1", "VWF", "KDR", "FLT1", "CLDN5", "EGFL7", "RAMP2", "EMCN", "AQP1",
    "ESAM", "CDH5", "TIE1", "TEK", "ROBO4", "RGS5", "PDGFRB", "ACTA2",
    "NTRK1", "NTRK2", "NTRK3", "RET", "TRPV1", "TRPA1", "TRPM8", "P2RX3",
    "CALCA", "TAC1", "NEFH", "NEFM", "SNAP25", "RBFOX3", "TUBB3", "MPZ",
    "S100B", "PLP1", "IL31RA", "OSMR", "NPPB", "SST", "MRGPRX1",
    "EPCAM", "KRT5", "KRT14", "KRT8", "KRT18", "MUC5AC", "MUC5B", "SCGB1A1",
    "FOXJ1", "DNAH5", "PTPRC", "CD3D", "CD3E", "MS4A1", "CD68", "CD14",
    "FCER1A", "TPSAB1", "COL1A1", "DCN", "LUM",
]))

series_path = "analysis/raw/GSE261706_series_matrix.txt.gz"
with gzip.open(series_path, "rt") as handle:
    lines = handle.readlines()
sample_accessions = []
titles = []
statuses = []
for line in lines:
    if line.startswith("!Sample_geo_accession"):
        sample_accessions = re.findall(r'"([^"]+)"', line)
    if line.startswith("!Sample_title"):
        titles = re.findall(r'"([^"]+)"', line)
    if line.startswith("!Sample_characteristics_ch1") and "subject status" in line:
        statuses = re.findall(r'"subject status: ([^"]+)"', line)
sample_titles = dict(zip(sample_accessions, titles))
sample_status = dict(zip(sample_accessions, statuses))
print("titles", sample_titles)

all_cells = []
sample_stats = []
for matrix_path in sorted(glob.glob(f"{RAW}/*_matrix.mtx.gz")):
    base = os.path.basename(matrix_path)
    gsm = base.split("_")[0]
    title = sample_titles[gsm]
    subject = title.replace("lane1", "").replace("lane2", "")
    condition = "AR" if title.startswith("AR") else "control"
    barcode_path = matrix_path.replace("_matrix.mtx.gz", "_barcodes.tsv.gz")
    feature_path = matrix_path.replace("_matrix.mtx.gz", "_features.tsv.gz")
    barcodes = pd.read_csv(barcode_path, sep="\t", header=None)[0].tolist()
    features = pd.read_csv(feature_path, sep="\t", header=None, names=["ensembl", "gene", "type"])
    gene_to_row = {}
    for row, gene in enumerate(features.gene):
        gene_to_row.setdefault(gene, []).append(row)
    present = [g for g in PANEL if g in gene_to_row]
    missing = [g for g in PANEL if g not in gene_to_row]
    chosen = {g: gene_to_row[g][0] for g in present}
    row_to_gene = {row: gene for gene, row in chosen.items()}
    print("reading", gsm, title, "cells", len(barcodes), "panel", len(present), "missing", missing, flush=True)
    with gzip.open(matrix_path, "rb") as handle:
        mat = mmread(handle).tocoo()
    rows = mat.row
    cols = mat.col
    values = mat.data.astype(np.float64)
    if rows.max() >= len(features) or cols.max() >= len(barcodes):
        raise ValueError(f"Unexpected matrix indices: {rows.max()}, {cols.max()}")
    total_counts = np.bincount(cols, weights=values, minlength=len(barcodes))
    n_genes = np.bincount(cols, minlength=len(barcodes))
    keep = np.isin(rows, list(row_to_gene))
    kept_rows = rows[keep]
    kept_cols = cols[keep]
    kept_values = values[keep]
    panel_counts = np.zeros((len(present), len(barcodes)), dtype=np.float32)
    gene_panel_index = {gene: index for index, gene in enumerate(present)}
    for row, col, value in zip(kept_rows, kept_cols, kept_values):
        gene = row_to_gene[int(row)]
        panel_counts[gene_panel_index[gene], int(col)] += value
    cell = pd.DataFrame({
        "barcode": barcodes, "GSM": gsm, "library": title, "subject": subject,
        "condition": condition, "total_counts": total_counts, "n_genes_detected": n_genes,
    })
    for index, gene in enumerate(present):
        cell[gene] = panel_counts[index]
    for gene in set(PANEL) - set(present):
        cell[gene] = 0.0
    endo_genes = ["PECAM1", "VWF", "KDR", "FLT1", "CLDN5", "EGFL7", "RAMP2", "EMCN", "AQP1", "ESAM", "CDH5", "TIE1", "TEK", "ROBO4"]
    neural_genes = ["NTRK1", "RET", "TRPV1", "TRPA1", "TRPM8", "P2RX3", "CALCA", "TAC1", "NEFH", "NEFM", "SNAP25", "TUBB3"]
    immune_genes = ["PTPRC", "CD3D", "CD3E", "MS4A1", "CD68", "CD14", "FCER1A", "TPSAB1"]
    epithelial_genes = ["EPCAM", "KRT5", "KRT14", "KRT8", "KRT18", "MUC5AC", "MUC5B", "SCGB1A1", "FOXJ1"]
    stromal_genes = ["COL1A1", "DCN", "LUM", "PDGFRB", "RGS5"]
    for name, genes in [("endothelial", endo_genes), ("neural", neural_genes), ("immune", immune_genes), ("epithelial", epithelial_genes), ("stromal", stromal_genes)]:
        cell[name + "_marker_count"] = (cell[genes] > 0).sum(axis=1)
    cell["endothelial_like"] = cell.endothelial_marker_count >= 2
    cell["neural_like"] = (cell.neural_marker_count >= 3) & (cell.SNAP25 > 0)
    cell["HRH1_detected"] = cell.HRH1 > 0
    cell["HRH1_CPM10k"] = cell.HRH1 / cell.total_counts * 10000
    all_cells.append(cell)
    sample_stats.append({
        "GSM": gsm, "library": title, "subject": subject, "condition": condition,
        "n_cells": int(len(cell)), "median_total_counts": float(np.median(total_counts)),
        "HRH1_positive": int(cell.HRH1_detected.sum()),
        "HRH1_fraction": float(cell.HRH1_detected.mean()),
        "endothelial_like": int(cell.endothelial_like.sum()),
        "endothelial_HRH1_positive": int((cell.endothelial_like & cell.HRH1_detected).sum()),
        "neural_like": int(cell.neural_like.sum()),
        "neural_HRH1_positive": int((cell.neural_like & cell.HRH1_detected).sum()),
    })
    del mat, rows, cols, values, panel_counts, cell

cells = pd.concat(all_cells, ignore_index=True)
cells.to_csv(f"{OUT}/nasal_cells_with_panel.tsv.gz", sep="\t", index=False, compression="gzip")
stats = pd.DataFrame(sample_stats)
stats.to_csv(f"{OUT}/nasal_sample_stats.tsv", sep="\t", index=False)

summary = {"samples": sample_stats, "n_cells": int(len(cells))}
for label, mask in [
    ("all", np.ones(len(cells), dtype=bool)),
    ("endothelial_like", cells.endothelial_like.values),
    ("neural_like", cells.neural_like.values),
    ("non_endothelial", ~cells.endothelial_like.values),
]:
    group = cells[mask]
    summary[label] = {
        "n": int(len(group)), "HRH1_positive": int(group.HRH1_detected.sum()),
        "fraction": float(group.HRH1_detected.mean()) if len(group) else None,
        "HRH1_counts": float(group.HRH1.sum()),
        "median_total_counts": float(group.total_counts.median()) if len(group) else None,
    }
subject_rows = []
for (subject, condition), group in cells.groupby(["subject", "condition"]):
    row = {"subject": subject, "condition": condition, "n_cells": int(len(group))}
    for label, mask in [("all", np.ones(len(group), dtype=bool)), ("endothelial", group.endothelial_like.values), ("neural", group.neural_like.values)]:
        subset = group[mask]
        row[f"{label}_n"] = int(len(subset))
        row[f"{label}_HRH1_positive"] = int(subset.HRH1_detected.sum())
        row[f"{label}_HRH1_fraction"] = float(subset.HRH1_detected.mean()) if len(subset) else None
        row[f"{label}_HRH1_CPM10k"] = float(subset.HRH1.sum() / subset.total_counts.sum() * 10000) if subset.total_counts.sum() else None
    subject_rows.append(row)
summary["by_subject"] = subject_rows
with open(f"{OUT}/nasal_summary.json", "w") as handle:
    json.dump(summary, handle, indent=2)
print(json.dumps(summary, indent=2))
