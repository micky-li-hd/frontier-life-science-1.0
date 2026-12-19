import csv
import gzip
import io
import json
import numpy as np
import pandas as pd
from scipy import stats

SERIES = "data/geo/GSE27411_series_matrix.txt.gz"
ANNOT = "data/geo/GPL6255.annot.gz"
GENES = ["ATP4A", "ATP4B", "HRH2", "CCKBR", "CHRM3", "KCNQ1", "KCNE2", "PGA5", "PGC", "MUC6"]

def read_series(path):
    with gzip.open(path, "rt") as handle:
        lines = handle.readlines()
    metadata = {}
    for line in lines:
        if line.startswith("!series_matrix_table_begin"):
            break
        if line.startswith("!Sample_"):
            fields = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
            metadata.setdefault(fields[0], []).append(fields[1:])
    begin = next(i for i, line in enumerate(lines) if line.startswith("!series_matrix_table_begin"))
    end = next(i for i, line in enumerate(lines) if line.startswith("!series_matrix_table_end"))
    table = pd.read_csv(io.StringIO("".join(lines[begin + 1:end])), sep="\t")
    table = table.set_index("ID_REF")
    samples = list(table.columns)
    sample_meta = pd.DataFrame({"GSM": samples})
    for key, values in metadata.items():
        if key == "!Sample_characteristics_ch1":
            for row in values:
                parsed = {}
                for gsm, value in zip(row[0:1] and samples, row):
                    if ":" in value:
                        k, v = value.split(":", 1)
                        parsed.setdefault(k.strip(), {})[gsm] = v.strip()
                for k, mapping in parsed.items():
                    sample_meta[k] = sample_meta.GSM.map(mapping)
        elif key in ["!Sample_title", "!Sample_source_name_ch1"]:
            row = values[0]
            sample_meta[key[8:].lower()] = sample_meta.GSM.map(dict(zip(samples, row)))
    return table, sample_meta

def read_annot(path):
    with gzip.open(path, "rt") as handle:
        lines = handle.readlines()
    begin = next(i for i, line in enumerate(lines) if line.startswith("!platform_table_begin"))
    end = next(i for i, line in enumerate(lines) if line.startswith("!platform_table_end"))
    return pd.read_csv(io.StringIO("".join(lines[begin + 1:end])), sep="\t", low_memory=False)

expression, meta = read_series(SERIES)
annot = read_annot(ANNOT)
map_rows = []
for gene in GENES:
    ids = annot.loc[annot["Gene symbol"].fillna("").str.split("///").apply(lambda xs: gene in [x.strip() for x in xs]), "ID"].tolist()
    print(gene, "probes", ids)
    for probe in ids:
        if probe in expression.index:
            values = expression.loc[probe].astype(float)
            map_rows.append({"gene": gene, "probe": probe, **values.to_dict()})
long_rows = []
for item in map_rows:
    for gsm in expression.columns:
        long_rows.append({"gene": item["gene"], "probe": item["probe"], "GSM": gsm, "log2_expression": item[gsm]})
long = pd.DataFrame(long_rows).merge(meta, on="GSM", how="left")
long.to_csv("analysis/results/gse27411_target_expression_long.tsv", sep="\t", index=False)
meta.to_csv("analysis/results/gse27411_sample_metadata.tsv", sep="\t", index=False)
print(meta[["GSM", "title", "disease state", "stomach region"]].to_string(index=False))

summary = long.groupby(["stomach region", "disease state", "gene"]).log2_expression.agg(["count", "mean", "std"]).reset_index()
summary.to_csv("analysis/results/gse27411_group_summary.tsv", sep="\t", index=False)
corpus = long[(long["stomach region"] == "corpus") & (long.gene.isin(["ATP4A", "ATP4B", "HRH2", "CCKBR", "CHRM3"]))]
print("\nCORPUS MEANS")
print(corpus.groupby(["gene", "disease state"]).log2_expression.agg(["count", "mean", "std"]).to_string(float_format=lambda x: f"{x:.3f}"))
test_genes = ["ATP4A", "ATP4B", "HRH2", "CCKBR", "CHRM3"]
tests = []
for gene in test_genes:
    sub = corpus[corpus.gene == gene]
    groups = {state: sub.loc[sub["disease state"] == state, "log2_expression"].values for state in ["non-infected", "infected", "atrophy"]}
    if all(len(v) >= 2 for v in groups.values()):
        f, anova_p = stats.f_oneway(*groups.values())
    else:
        f, anova_p = np.nan, np.nan
    for state in ["infected", "atrophy"]:
        if len(groups[state]) >= 2 and len(groups["non-infected"]) >= 2:
            t, p = stats.ttest_ind(groups[state], groups["non-infected"], equal_var=False)
            diff = groups[state].mean() - groups["non-infected"].mean()
        else:
            t, p, diff = np.nan, np.nan, np.nan
        tests.append({"gene": gene, "comparison": state + "_vs_noninfected", "difference_log2": diff, "welch_t": t, "p": p, "anova_p": anova_p})
tests = pd.DataFrame(tests)
tests["p_bh_within_comparison"] = np.nan
for comparison in tests.comparison.unique():
    mask = (tests.comparison == comparison) & tests.p.notna()
    pvals = tests.loc[mask, "p"].values
    order = np.argsort(pvals)
    adjusted = np.empty_like(pvals)
    running = 1.0
    for rank in range(len(pvals) - 1, -1, -1):
        idx = order[rank]
        running = min(running, pvals[idx] * len(pvals) / (rank + 1))
        adjusted[idx] = running
    tests.loc[mask, "p_bh_within_comparison"] = adjusted
tests.to_csv("analysis/results/gse27411_tests.tsv", sep="\t", index=False)
print("\nTESTS")
print(tests[tests.gene.isin(["ATP4A", "ATP4B", "HRH2", "CCKBR", "CHRM3"])].to_string(index=False, float_format=lambda x: f"{x:.4g}"))
