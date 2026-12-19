#!/usr/bin/env python3
import gzip
import json
import warnings

import numpy as np
import pandas as pd
import rdata
from scipy import sparse

warnings.filterwarnings("ignore")
RDS = "analysis/raw/GSE197289_snRNA-seq_human_raw_counts.RDS.gz"
META = "analysis/raw/GSE197289_snRNA-seq_human_barcode_meta.csv.gz"
OUT = "analysis/processed"

PANEL = [
    "HRH1", "HRH2", "HRH3", "HRH4",
    "PTPRC", "PECAM1", "VWF", "KDR", "CLDN5", "FLT1", "RGS5", "PDGFRB", "ACTA2",
    "EPCAM", "KRT5", "KRT14", "MUC5AC", "MUC5B", "SCGB1A1", "FOXJ1",
    "NTRK1", "NTRK2", "NTRK3", "RET", "TRPV1", "TRPA1", "TRPM8", "P2RX3",
    "CALCA", "TAC1", "NEFH", "NEFM", "SST", "MRGPRX1", "MRGPRX3", "MRGPRD",
    "PIEZO2", "NPPB", "IL31RA", "OSMR", "HRH1",
]


def symbol(tag):
    return tag.value.value.decode()


def attributes(node):
    result = {}
    while node is not None and node.info.type.name != "NILVALUE":
        result[symbol(node.tag)] = node.value[0]
        node = node.value[1]
    return result


def char_vector(obj):
    return [x.value.decode() if isinstance(x.value, bytes) else str(x.value) for x in obj.value]


with gzip.open(RDS, "rb") as handle:
    root = rdata.parser.parse_file(handle).object
attrs = attributes(root.attributes)
genes = char_vector(attrs["Dimnames"].value[0])
barcodes = char_vector(attrs["Dimnames"].value[1])
dim = attrs["Dim"].value
i = attrs["i"].value
p = attrs["p"].value
x = attrs["x"].value
print("dim", dim, "genes", len(genes), "barcodes", len(barcodes), "nnz", len(i), "x range", x.min(), x.max())
assert tuple(dim) == (len(genes), len(barcodes))
assert len(p) == len(barcodes) + 1

gene_index = {gene: index for index, gene in enumerate(genes)}
missing = [gene for gene in PANEL if gene not in gene_index]
selected_genes = [gene for gene in dict.fromkeys(PANEL) if gene in gene_index]
selected_rows = np.array([gene_index[gene] for gene in selected_genes], dtype=np.int64)
row_to_panel = {row: index for index, row in enumerate(selected_rows)}
keep = np.isin(i, selected_rows)
kept_i = i[keep]
kept_x = x[keep]
positions = np.flatnonzero(keep)
columns = np.searchsorted(p, positions, side="right") - 1
panel_rows = np.array([row_to_panel[int(row)] for row in kept_i], dtype=np.int64)
panel = sparse.coo_matrix((kept_x, (panel_rows, columns)), shape=(len(selected_genes), len(barcodes))).tocsr()
print("panel nnz", panel.nnz, "missing", missing)

meta = pd.read_csv(META)
meta = meta.set_index("V1").loc[barcodes].reset_index().rename(columns={"index": "barcode", "V1": "barcode"})
assert len(meta) == len(barcodes)
for index, gene in enumerate(selected_genes):
    meta[gene] = np.asarray(panel.getrow(index).todense()).ravel()
meta["HRH1_detected"] = meta["HRH1"] > 0
meta["neuron"] = meta["class"].eq("neuron")
meta["endothelial_marker_count"] = (meta[["PECAM1", "VWF", "KDR", "CLDN5", "FLT1"]] > 0).sum(axis=1)
meta["endothelial_like"] = meta["endothelial_marker_count"] >= 2
meta["sensory_nociceptor_like"] = (meta[["TRPV1", "TRPA1", "NTRK1", "RET", "P2RX3", "CALCA", "TAC1"]] > 0).sum(axis=1) >= 2
meta.to_csv(f"{OUT}/tg_human_cells_with_panel.tsv.gz", sep="\t", index=False, compression="gzip")
sparse.save_npz(f"{OUT}/tg_human_panel_counts.npz", panel)
with open(f"{OUT}/tg_human_panel_genes.json", "w") as handle:
    json.dump(selected_genes, handle)

summary = {
    "n_cells": int(len(meta)),
    "n_neurons": int(meta.neuron.sum()),
    "n_nonneurons": int((~meta.neuron).sum()),
    "HRH1_total_counts": int(meta.HRH1.sum()),
    "HRH1_detected_cells": int(meta.HRH1_detected.sum()),
    "HRH1_detected_fraction": float(meta.HRH1_detected.mean()),
    "missing_panel_genes": missing,
    "by_donor_class": [],
    "by_subtype": [],
    "hrh1_positive_neuron_markers": {},
    "hrh1_positive_vascular_markers": {},
}
for (donor, neuron), group in meta.groupby(["donor", "neuron"]):
    summary["by_donor_class"].append({
        "donor": str(donor), "neuron": bool(neuron), "n": int(len(group)),
        "HRH1_positive": int(group.HRH1_detected.sum()),
        "fraction": float(group.HRH1_detected.mean()),
        "counts_per_1000_cells": float(group.HRH1.sum() / len(group) * 1000),
    })
for subtype, group in meta.groupby("subtype"):
    summary["by_subtype"].append({
        "subtype": subtype, "class": str(group["class"].iloc[0]), "n": int(len(group)),
        "HRH1_positive": int(group.HRH1_detected.sum()),
        "fraction": float(group.HRH1_detected.mean()),
        "mean_counts": float(group.HRH1.mean()),
        "PECAM1_positive": int((group.PECAM1 > 0).sum()) if "PECAM1" in group else None,
        "VWF_positive": int((group.VWF > 0).sum()) if "VWF" in group else None,
    })
pos_neurons = meta[meta.HRH1_detected & meta.neuron]
for gene in ["TRPV1", "TRPA1", "TRPM8", "NTRK1", "RET", "P2RX3", "CALCA", "TAC1", "Nefh".upper(), "NEFH", "SST", "NPPB", "IL31RA", "OSMR"]:
    if gene in meta:
        summary["hrh1_positive_neuron_markers"][gene] = {
            "positive": int((pos_neurons[gene] > 0).sum()), "n_HRH1_positive_neurons": int(len(pos_neurons))
        }
pos_vasc = meta[meta.HRH1_detected & meta.subtype.eq("Vascular")]
for gene in ["PECAM1", "VWF", "KDR", "CLDN5", "FLT1", "RGS5", "PDGFRB", "ACTA2"]:
    if gene in meta:
        summary["hrh1_positive_vascular_markers"][gene] = {
            "positive": int((pos_vasc[gene] > 0).sum()), "n_HRH1_positive_vascular": int(len(pos_vasc))
        }
with open(f"{OUT}/tg_human_summary.json", "w") as handle:
    json.dump(summary, handle, indent=2)
print(json.dumps(summary, indent=2)[:20000])
