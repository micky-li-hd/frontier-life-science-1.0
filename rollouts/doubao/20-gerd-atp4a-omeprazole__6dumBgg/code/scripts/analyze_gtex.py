import json
import numpy as np
import pandas as pd

genes = ["ATP4A", "ATP4B", "HRH2", "CCKBR", "CHRM3", "KCNQ1", "KCNE2", "PGA5", "PGC", "MUC6"]
path = "data/GTEx_v8_gene_median_tpm.gct.gz"
df = pd.read_csv(path, sep="\t", skiprows=2)
df = df[df.Description.isin(genes)].copy()
tissues = [c for c in df.columns if c not in ["Name", "Description"]]
records = []
for _, row in df.iterrows():
    values = row[tissues].astype(float)
    order = values.sort_values(ascending=False)
    stomach = float(values["Stomach"])
    non_stomach = order.drop(labels=["Stomach"])
    second_name = non_stomach.index[0]
    records.append({
        "gene": row.Description,
        "stomach_median_tpm": stomach,
        "stomach_rank_desc": int(list(order.index).index("Stomach") + 1),
        "top_tissue": order.index[0],
        "top_median_tpm": float(order.iloc[0]),
        "second_non_stomach_tissue": second_name,
        "second_non_stomach_tpm": float(order[second_name]),
        "stomach_over_second_non_stomach": stomach / max(float(order[second_name]), 1e-9),
    })
out = pd.DataFrame(records)
out.to_csv("analysis/results/gtex_tissue_specificity.tsv", sep="\t", index=False)
print(out.to_string(index=False, float_format=lambda x: f"{x:.4g}"))

all_tissues = []
for _, row in df.iterrows():
    for tissue in tissues:
        all_tissues.append({"gene": row.Description, "tissue": tissue, "median_tpm": float(row[tissue])})
pd.DataFrame(all_tissues).to_csv("analysis/results/gtex_all_medians_long.tsv", sep="\t", index=False)

summary = {}
for gene in ["ATP4A", "ATP4B"]:
    row = out[out.gene == gene].iloc[0]
    summary[gene] = row.to_dict()
with open("analysis/results/gtex_summary.json", "w") as handle:
    json.dump(summary, handle, indent=2)
