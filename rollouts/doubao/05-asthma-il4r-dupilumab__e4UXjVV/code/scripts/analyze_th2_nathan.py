import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, "/app/analysis/scripts")
from coloc_analysis import coloc

ROOT = Path("/app/analysis")
G = "ENSG00000077238"
g = pd.read_csv(ROOT / "data/GCST90399686_asthma_16_26.8_27.9.tsv", sep="\t")
g = g[(g.is_strand_flip == "no") & (g.is_diff_AF_gnomAD == "no")].copy()
g = g.rename(columns={
    "base_pair_location": "position", "other_allele": "g_ref",
    "effect_allele": "g_alt", "beta": "g_beta", "standard_error": "g_se",
    "p_value": "g_p", "rsid": "g_rsid",
})
g = g[["position", "g_ref", "g_alt", "g_beta", "g_se", "g_p", "g_rsid", "N_case", "N_ctrl"]]

files = {
    "Nathan_Th2": "eqtl_Nathan_CD4_Th2_QTD000677_IL4R.parquet.tsv",
    "Nathan_CD161pos_Th2": "eqtl_Nathan_CD4_CD161pos_Th2_QTD000668_IL4R.parquet.tsv",
    "Nathan_Th1": "eqtl_Nathan_CD4_Th1_QTD000683_IL4R.parquet.tsv",
    "Nathan_Th17": "eqtl_Nathan_CD4_Th17_QTD000688_IL4R.parquet.tsv",
    "Nathan_CCR4posICOSpos_central": "eqtl_Nathan_CD4_CCR4posICOSpos_central_QTD000660_IL4R.parquet.tsv",
    "Nathan_Treg": "eqtl_Nathan_CD4_Treg_QTD000687_IL4R.parquet.tsv",
    "Schmiedel_Th2_memory": "eqtl_Schmiedel_Th2_memory_QTD000454_IL4R.r8.parquet.tsv",
    "DICE_Th2": "eqtl_DICE_Th2_QTD001017_IL4R.parquet.tsv",
}
windows = [
    (27000000, 27700000, "tested_region"),
    (27213462, 27465558, "gene_pm250kb"),
    (27330000, 27375000, "common_asthma_isoform_window"),
    (27340000, 27365000, "isoform_lead_25kb"),
    (27200000, 27330000, "total_eqtl_lead_side"),
    (27330000, 27350000, "common_80kb"),
]

def harmonize(path):
    e = pd.read_csv(path, sep="\t", low_memory=False)
    if "gene_id" in e:
        e = e[(e.molecular_trait_id == G) | (e.gene_id == G)]
    else:
        e = e[e.molecular_trait_id == G]
    e = e.drop_duplicates("variant").rename(columns={
        "ref": "e_ref", "alt": "e_alt", "pvalue": "e_p",
        "beta": "e_beta", "se": "e_se", "rsid": "e_rsid",
    })
    e = e[["position", "e_ref", "e_alt", "e_beta", "e_se", "e_p", "e_rsid", "variant", "type"]]
    m = e.merge(g, on="position", how="inner")
    m = m[(m.e_ref == m.g_ref) & (m.e_alt == m.g_alt) &
          (m.type == "SNP") & (m.e_se > 0) & (m.g_se > 0)].copy()
    return m

def wald(row):
    theta = row.g_beta / row.e_beta
    se = np.sqrt((row.g_se / row.e_beta) ** 2 +
                 (row.g_beta * row.e_se / row.e_beta ** 2) ** 2)
    return pd.Series({
        "theta": theta, "theta_se": se, "ci_low": theta - 1.96 * se,
        "ci_high": theta + 1.96 * se, "p": 2 * norm.sf(abs(theta / se)),
        "F": (row.e_beta / row.e_se) ** 2,
    })

merged = {}
top_rows = []
mr_rows = []
coloc_rows = []
for label, filename in files.items():
    path = ROOT / "data" / filename
    if not path.exists():
        print("MISSING", label, path)
        continue
    m = harmonize(path)
    merged[label] = m
    print("\nDATASET", label, "merged", len(m))
    top = m.nsmallest(10, "e_p").iloc[0]
    print("TOP_EQTL", top[["e_rsid", "position", "e_beta", "e_se", "e_p", "g_beta", "g_p"]].to_dict())
    top_rows.append({"dataset": label, "n_snps": len(m), **top.to_dict()})
    for rsid in ["rs8060025", "rs1110470", "rs6498011", "rs1805010"]:
        q = m[m.e_rsid == rsid]
        if len(q) == 1:
            r = q.iloc[0]
            mr = {"dataset": label, "rsid": rsid, "position": int(r.position),
                  "e_beta": r.e_beta, "e_se": r.e_se, "e_p": r.e_p,
                  "g_beta": r.g_beta, "g_se": r.g_se, "g_p": r.g_p}
            mr.update(wald(r).to_dict())
            mr_rows.append(mr)
    for start, end, window in windows:
        d = m[(m.position >= start) & (m.position <= end)].drop_duplicates("position")
        if len(d) < 30:
            continue
        result = coloc(d.e_beta, d.e_se, d.g_beta, d.g_se)
        idx = result.pop("top_shared_index")
        r = d.iloc[idx]
        result.update({"dataset": label, "window": window, "start": start, "end": end,
                       "nsnps": len(d), "top_rsid": r.e_rsid, "top_position": int(r.position),
                       "top_e_p": r.e_p, "top_g_p": r.g_p})
        coloc_rows.append(result)

# Exploratory inverse-variance meta-analysis across the three Th2 datasets.
th2_labels = [x for x in ["Nathan_Th2", "Schmiedel_Th2_memory", "DICE_Th2"] if x in merged]
if len(th2_labels) >= 2:
    keys = ["position", "e_ref", "e_alt"]
    meta = None
    for label in th2_labels:
        d = merged[label][keys + ["e_beta", "e_se", "e_p", "e_rsid"]].copy()
        d = d.rename(columns={c: f"{c}_{label}" for c in ["e_beta", "e_se", "e_p", "e_rsid"]})
        if meta is None:
            meta = d
        else:
            meta = meta.merge(d, on=keys, how="inner")
    g_unique = g.drop_duplicates(["position", "g_ref", "g_alt"])
    meta = meta.merge(
        g_unique,
        left_on=["position", "e_ref", "e_alt"],
        right_on=["position", "g_ref", "g_alt"],
        how="inner",
    )
    betas = np.column_stack([meta[f"e_beta_{x}"] for x in th2_labels])
    ses = np.column_stack([meta[f"e_se_{x}"] for x in th2_labels])
    weights = 1 / ses ** 2
    meta["e_beta"] = (weights * betas).sum(axis=1) / weights.sum(axis=1)
    meta["e_se"] = np.sqrt(1 / weights.sum(axis=1))
    meta["e_p"] = 2 * norm.sf(abs(meta.e_beta / meta.e_se))
    meta["e_rsid"] = meta[f"e_rsid_{th2_labels[0]}"]
    meta["g_beta"] = meta["g_beta"].astype(float)
    meta["g_se"] = meta["g_se"].astype(float)
    meta["g_p"] = meta["g_p"].astype(float)
    meta = meta[(meta.e_se > 0) & (meta.g_se > 0)].copy()
    merged["Th2_inverse_variance_meta"] = meta
    print("\nMETA Th2 labels", th2_labels, "merged", len(meta))
    print("TOP_META", meta.nsmallest(10, "e_p")[["e_rsid", "position", "e_beta", "e_se", "e_p", "g_p"]].to_string(index=False))
    top = meta.nsmallest(1, "e_p").iloc[0]
    top_rows.append({"dataset": "Th2_inverse_variance_meta", "n_snps": len(meta), **top.to_dict()})
    for rsid in ["rs8060025", "rs1110470", "rs6498011", "rs1805010"]:
        q = meta[meta.e_rsid == rsid]
        if len(q) == 1:
            r = q.iloc[0]
            mr = {"dataset": "Th2_inverse_variance_meta", "rsid": rsid, "position": int(r.position),
                  "e_beta": r.e_beta, "e_se": r.e_se, "e_p": r.e_p,
                  "g_beta": r.g_beta, "g_se": r.g_se, "g_p": r.g_p}
            mr.update(wald(r).to_dict())
            mr_rows.append(mr)
    for start, end, window in windows:
        d = meta[(meta.position >= start) & (meta.position <= end)].drop_duplicates("position")
        if len(d) < 30:
            continue
        result = coloc(d.e_beta, d.e_se, d.g_beta, d.g_se)
        idx = result.pop("top_shared_index")
        r = d.iloc[idx]
        result.update({"dataset": "Th2_inverse_variance_meta", "window": window,
                       "start": start, "end": end, "nsnps": len(d),
                       "top_rsid": r.e_rsid, "top_position": int(r.position),
                       "top_e_p": r.e_p, "top_g_p": r.g_p})
        coloc_rows.append(result)

pd.DataFrame(top_rows).to_csv(ROOT / "results/nathan_th2_top_eqtl.tsv", sep="\t", index=False)
pd.DataFrame(mr_rows).to_csv(ROOT / "results/nathan_th2_targeted_mr.tsv", sep="\t", index=False)
coloc = pd.DataFrame(coloc_rows)
coloc.to_csv(ROOT / "results/nathan_cd4_coloc.tsv", sep="\t", index=False)
print("\nTARGETED MR")
print(pd.DataFrame(mr_rows)[["dataset", "rsid", "e_p", "g_p", "theta", "theta_se", "p", "F"]].to_string(index=False, float_format=lambda x: f"{x:.4g}"))
print("\nCOLOC")
print(coloc[["dataset", "window", "nsnps", "PP.H3", "PP.H4", "top_rsid", "top_e_p", "top_g_p"]].to_string(index=False, float_format=lambda x: f"{x:.4g}"))
