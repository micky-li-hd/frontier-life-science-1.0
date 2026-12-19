import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path("/app")
REGION = ROOT / "data/raw/gwas/regions"
FIG = ROOT / "analysis/figures"
FIG.mkdir(parents=True, exist_ok=True)
coords = json.loads((REGION / "manifest.json").read_text())["gene_coordinates"]
datasets = [
    ("GCST90000016", "GCST90000016", 7),
    ("GCST90468142", "GCST90468142", 7),
    ("FinnGen_R11", "FinnGen_R11_G6_MIGRAINE", 6),
]
genes = ["CALCA", "CALCRL", "RAMP1"]
fig, axes = plt.subplots(len(genes), len(datasets), figsize=(14, 10), squeeze=False)
for row, gene in enumerate(genes):
    locus = coords[gene]
    start = locus["start"] - 500_000
    end = locus["end"] + 500_000
    for col, (label, prefix, pindex) in enumerate(datasets):
        ax = axes[row][col]
        path = REGION / f"{prefix}_{gene}_plus1Mb.tsv"
        positions = []
        neglogp = []
        for line in path.read_text().splitlines():
            fields = line.split("\t")
            try:
                pos = int(fields[1])
                pvalue = float(fields[pindex])
            except (ValueError, IndexError):
                continue
            if start <= pos <= end and 0 < pvalue <= 1:
                positions.append(pos / 1e6)
                neglogp.append(-np.log10(pvalue))
        ax.scatter(positions, neglogp, s=5, alpha=0.35, linewidths=0)
        ax.axhline(-np.log10(5e-8), color="red", linestyle="--", linewidth=0.8)
        ax.axhline(-np.log10(1e-5), color="orange", linestyle=":", linewidth=0.8)
        ax.axvspan(locus["start"] / 1e6, locus["end"] / 1e6, color="grey", alpha=0.2)
        if neglogp:
            ax.set_title(f"{gene} | {label}\nmin p={10 ** -max(neglogp):.2g}", fontsize=9)
        else:
            ax.set_title(f"{gene} | {label}", fontsize=9)
        ax.set_xlabel("GRCh38 position (Mb)", fontsize=8)
        ax.set_ylabel("-log10(P)", fontsize=8)
        ax.tick_params(labelsize=8)
fig.tight_layout()
fig.savefig(FIG / "migraine_cgrp_loci.png", dpi=180)
print(FIG / "migraine_cgrp_loci.png")
