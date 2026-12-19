import glob
import json
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

genes = ["ATP4A", "ATP4B", "HRH2", "CCKBR", "CHRM3", "KCNQ1", "KCNE2", "PGA5", "PGC", "MUC6"]
frames = []
for path in sorted(glob.glob("data/GTEx_v8_*_tpm.gct.gz")):
    tissue = os.path.basename(path).replace("GTEx_v8_", "").replace("_tpm.gct.gz", "")
    if tissue == "gene_median":
        continue
    df = pd.read_csv(path, sep="\t", skiprows=2)
    df = df[df.Description.isin(genes)].set_index("Description")
    sample_cols = [c for c in df.columns if c not in ["Name"]]
    long = df[sample_cols].T
    long.index.name = "SAMPID"
    long = long.reset_index()
    long["tissue_file"] = tissue
    frames.append(long)
    print(tissue, "samples", len(long), "genes", len(df))
all_samples = pd.concat(frames, ignore_index=True)
all_samples.to_csv("analysis/results/gtex_selected_sample_tpm.tsv", sep="\t", index=False)
rows = []
for tissue, sub in all_samples.groupby("tissue_file"):
    for gene in genes:
        x = sub[gene].astype(float)
        rows.append({
            "tissue": tissue,
            "gene": gene,
            "n": len(x),
            "median": x.median(),
            "q1": x.quantile(.25),
            "q3": x.quantile(.75),
            "min": x.min(),
            "max": x.max(),
            "fraction_gt_1tpm": (x > 1).mean(),
        })
stats = pd.DataFrame(rows)
stats.to_csv("analysis/results/gtex_sample_distributions.tsv", sep="\t", index=False)
for tissue, sub in all_samples.groupby("tissue_file"):
    print("\n", tissue)
    print(stats[stats.tissue == tissue][["gene", "n", "median", "q1", "q3", "fraction_gt_1tpm"]].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
stomach = all_samples[all_samples.tissue_file == "stomach"]
correlations = []
for gene in genes:
    rho, p = spearmanr(stomach.ATP4A, stomach[gene])
    correlations.append({"gene": gene, "n": len(stomach), "spearman_vs_ATP4A": rho, "p": p})
corr = pd.DataFrame(correlations)
corr.to_csv("analysis/results/gtex_stomach_correlations.tsv", sep="\t", index=False)
print("\nStomach Spearman correlations vs ATP4A")
print(corr.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
