import glob
import json
import os
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

GENES = [
    "ATP4A", "ATP4B", "HRH2", "CCKBR", "CHRM3", "HRH1", "CHRM1", "CHRM2",
    "KCNQ1", "KCNE2", "SLC26A7", "SLC4A2", "CLDN18", "MUC6", "PGA5", "PGC",
    "GIF", "TFF1", "TFF2", "GAST", "EPCAM", "KRT8", "KRT18", "PTPRC"
]
SAMPLE_META = {
    "GSM8183356": {"patient": "naive6", "region": "antrum"},
    "GSM8183357": {"patient": "naive6", "region": "body"},
    "GSM8183358": {"patient": "naive6", "region": "fundus"},
    "GSM8183359": {"patient": "naive7", "region": "antrum"},
    "GSM8183360": {"patient": "naive7", "region": "body"},
    "GSM8183361": {"patient": "naive7", "region": "fundus"},
}

def read_10x(path):
    with h5py.File(path, "r") as handle:
        shape = tuple(int(x) for x in handle["matrix/shape"][:])
        data = handle["matrix/data"][:]
        indices = handle["matrix/indices"][:]
        indptr = handle["matrix/indptr"][:]
        genes = np.array([x.decode() for x in handle["matrix/features/name"][:]])
        barcodes = np.array([x.decode() for x in handle["matrix/barcodes"][:]])
    matrix = sparse.csc_matrix((data, indices, indptr), shape=shape)
    return matrix, genes, barcodes

def main():
    os.makedirs("analysis/results", exist_ok=True)
    rows = []
    cell_rows = []
    for path in sorted(glob.glob("data/geo/GSE263018/*_raw_feature_bc_matrix.h5")):
        gsm = os.path.basename(path).split("_")[0]
        matrix, genes, barcodes = read_10x(path)
        gene_to_idx = {}
        for idx, gene in enumerate(genes):
            gene_to_idx.setdefault(gene, idx)
        total = np.asarray(matrix.sum(axis=0)).ravel()
        detected = np.diff(matrix.indptr)
        mito_idx = np.array([i for i, g in enumerate(genes) if g.startswith("MT-")])
        mito = np.asarray(matrix[mito_idx, :].sum(axis=0)).ravel() if len(mito_idx) else np.zeros(shape[1])
        qc = (total >= 500) & (detected >= 200) & ((mito / np.maximum(total, 1)) <= 0.20)
        clean = matrix[:, qc].tocsr()
        clean_barcodes = barcodes[qc]
        clean_total = total[qc]
        values = {}
        for gene in GENES:
            if gene in gene_to_idx:
                values[gene] = np.asarray(clean[gene_to_idx[gene], :].todense()).ravel()
            else:
                values[gene] = np.zeros(clean.shape[1], dtype=int)
        atp4a = values["ATP4A"]
        atp4b = values["ATP4B"]
        groups = {
            "all_qc": np.ones(len(atp4a), dtype=bool),
            "ATP4A_any": atp4a > 0,
            "ATP4A_ATP4B_any": (atp4a > 0) & (atp4b > 0),
            "ATP4A_high": atp4a >= 2,
            "ATP4A_ATP4B_high": (atp4a >= 2) & (atp4b >= 2),
            "other_epithelial": (atp4a == 0) & (atp4b == 0),
        }
        for group_name, mask in groups.items():
            n = int(mask.sum())
            row = {
                "gsm": gsm,
                "patient": SAMPLE_META[gsm]["patient"],
                "region": SAMPLE_META[gsm]["region"],
                "group": group_name,
                "n_cells": n,
                "median_umis": float(np.median(clean_total[mask])) if n else np.nan,
            }
            for gene in GENES:
                x = values[gene][mask]
                row[f"{gene}_detect_frac"] = float(np.mean(x > 0)) if n else np.nan
                norm = np.log1p(x / np.maximum(clean_total[mask], 1) * 10000)
                row[f"{gene}_mean_log1p_cp10k"] = float(np.mean(norm)) if n else np.nan
                row[f"{gene}_mean_counts"] = float(np.mean(x)) if n else np.nan
            rows.append(row)
        selected = pd.DataFrame({
            "gsm": gsm,
            "patient": SAMPLE_META[gsm]["patient"],
            "region": SAMPLE_META[gsm]["region"],
            "barcode": clean_barcodes,
            "total_umis": clean_total,
            "ATP4A": atp4a,
            "ATP4B": atp4b,
            "HRH2": values["HRH2"],
            "CCKBR": values["CCKBR"],
            "CHRM3": values["CHRM3"],
            "PGA5": values["PGA5"],
            "PGC": values["PGC"],
            "GIF": values["GIF"],
            "MUC6": values["MUC6"],
            "CLDN18": values["CLDN18"],
        })
        cell_rows.append(selected)
        print(gsm, SAMPLE_META[gsm], "raw_barcodes", len(barcodes), "qc_cells", int(qc.sum()),
              "ATP4A+", int((atp4a > 0).sum()), "double+", int(((atp4a > 0) & (atp4b > 0)).sum()),
              "double_high", int(((atp4a >= 2) & (atp4b >= 2)).sum()))
    result = pd.DataFrame(rows)
    result.to_csv("analysis/results/scrna_group_statistics.tsv", sep="\t", index=False)
    cells = pd.concat(cell_rows, ignore_index=True)
    cells.to_csv("analysis/results/scrna_selected_cell_counts.tsv.gz", sep="\t", index=False, compression="gzip")
    summary = {}
    for region in ["antrum", "body", "fundus"]:
        sub = result[(result.region == region) & (result.group == "all_qc")]
        summary[region] = {
            "samples": int(sub.gsm.nunique()),
            "qc_cells_sum": int(sub.n_cells.sum()),
            "ATP4A_detected_cells_sum": int((cells[(cells.region == region)].ATP4A > 0).sum()),
            "ATP4A_ATP4B_double_positive_sum": int(((cells[(cells.region == region)].ATP4A > 0) & (cells[(cells.region == region)].ATP4B > 0)).sum()),
        }
    with open("analysis/results/scrna_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
