#!/usr/bin/env python3
import csv
import gzip
import hashlib
import io
import json
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from Bio.PDB import PDBParser, parse_pdb_header

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TAB = ROOT / "analysis" / "tables"
TAB.mkdir(parents=True, exist_ok=True)

FEVER_TARGETS = [
    "Ptgs1", "Ptgs2", "Ptges", "Ptges2", "Ptges3", "Ptger2", "Ptger4",
    "Il1b", "Il6", "Tnf", "Fos", "Nos2", "Jun",
]
RAT_TARGETS = ["Ptgs1", "Ptgs2", "Ptges", "Ptges2", "Ptges3", "Ptger2", "Ptger4", "Il1b", "Tnf", "Fos"]
PAIN_TARGETS = ["PTGS1", "PTGS2", "PTGES", "PTGES2", "PTGES3", "PTGER2", "PTGER4", "IL1B", "TNF", "IL6"]
DRG_TARGETS = ["Ptgs1", "Ptgs2", "Ptges", "Ptges2", "Ptges3", "Ptger2", "Ptger4", "Scn10a", "Trpv1", "Gfap", "Aif1"]
HUMAN_NEURON_TARGETS = ["PTGS1", "PTGS2", "PTGES", "PTGES2", "PTGES3", "PTGER2", "PTGER4", "TRPV1", "SCN10A", "IL1B", "TNF"]


def bh_adjust(pvalues):
    values = np.asarray(pvalues, dtype=float)
    result = np.full(values.shape, np.nan)
    valid = np.isfinite(values)
    p = values[valid]
    n = len(p)
    if n == 0:
        return result
    order = np.argsort(p)
    adjusted = np.empty(n)
    previous = 1.0
    for reverse_rank, index in enumerate(order[::-1], start=1):
        rank = n - reverse_rank + 1
        candidate = min(previous, p[index] * n / rank)
        adjusted[index] = candidate
        previous = candidate
    result[valid] = adjusted
    return result


def welch_test(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return {"n1": n1, "n2": n2, "diff": np.nan, "lo": np.nan, "hi": np.nan, "p": np.nan, "df": np.nan}
    mean1, mean2 = a.mean(), b.mean()
    var1, var2 = a.var(ddof=1), b.var(ddof=1)
    component1, component2 = var1 / n1, var2 / n2
    se2 = component1 + component2
    if se2 <= 0:
        if mean1 == mean2:
            p = 1.0
        else:
            p = 0.0
        return {"n1": n1, "n2": n2, "diff": mean1 - mean2, "lo": mean1 - mean2, "hi": mean1 - mean2, "p": p, "df": np.nan}
    df = se2 ** 2 / (component1 ** 2 / (n1 - 1) + component2 ** 2 / (n2 - 1))
    difference = mean1 - mean2
    se = np.sqrt(se2)
    tstat = difference / se
    p = 2 * stats.t.sf(abs(tstat), df)
    critical = stats.t.ppf(0.975, df)
    return {"n1": n1, "n2": n2, "diff": difference, "lo": difference - critical * se, "hi": difference + critical * se, "p": p, "df": df, "se": se}


def one_sample_test(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 2:
        return {"n": n, "mean": x.mean() if n else np.nan, "lo": np.nan, "hi": np.nan, "p": np.nan, "df": np.nan, "se": np.nan}
    mean = x.mean()
    se = x.std(ddof=1) / np.sqrt(n)
    if se == 0:
        p = 1.0 if mean == 0 else 0.0
        return {"n": n, "mean": mean, "lo": mean, "hi": mean, "p": p, "df": n - 1, "se": se}
    df = n - 1
    tstat = mean / se
    p = 2 * stats.t.sf(abs(tstat), df)
    critical = stats.t.ppf(0.975, df)
    return {"n": n, "mean": mean, "lo": mean - critical * se, "hi": mean + critical * se, "p": p, "df": df, "se": se}


def welch_pvalues_matrix(matrix, columns1, columns2):
    a = matrix.loc[:, columns1].to_numpy(dtype=float)
    b = matrix.loc[:, columns2].to_numpy(dtype=float)
    valid = np.isfinite(a).all(axis=1) & np.isfinite(b).all(axis=1)
    pvalues = np.full(matrix.shape[0], np.nan)
    a = a[valid]
    b = b[valid]
    n1, n2 = a.shape[1], b.shape[1]
    v1 = a.var(axis=1, ddof=1)
    v2 = b.var(axis=1, ddof=1)
    c1, c2 = v1 / n1, v2 / n2
    se2 = c1 + c2
    df = se2 ** 2 / (c1 ** 2 / (n1 - 1) + c2 ** 2 / (n2 - 1))
    difference = a.mean(axis=1) - b.mean(axis=1)
    tstat = np.divide(difference, np.sqrt(se2), out=np.full_like(difference, np.nan), where=se2 > 0)
    p = 2 * stats.t.sf(np.abs(tstat), df)
    p[(se2 == 0) & (difference == 0)] = 1.0
    p[(se2 == 0) & (difference != 0)] = 0.0
    pvalues[valid] = p
    return pvalues


def one_sample_pvalues_matrix(matrix):
    a = np.asarray(matrix, dtype=float)
    n = a.shape[1]
    mean = a.mean(axis=1)
    se = a.std(axis=1, ddof=1) / np.sqrt(n)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = 2 * stats.t.sf(np.abs(mean / se), n - 1)
    p[(se == 0) & (mean == 0)] = 1.0
    p[(se == 0) & (mean != 0)] = 0.0
    return p


def read_geo_metadata(path):
    groups = {}
    with gzip.open(path, "rt", errors="replace") as handle:
        for line in handle:
            if not line.startswith("!Sample_"):
                continue
            key, remainder = line.rstrip("\n").split("\t", 1)
            values = next(csv.reader([remainder], delimiter="\t", quotechar='"'))
            groups.setdefault(key, []).append(values)
    n = len(groups["!Sample_geo_accession"][0])
    data = {"GSM": groups["!Sample_geo_accession"][0]}
    simple = {"!Sample_title": "title", "!Sample_source_name_ch1": "source", "!Sample_organism_ch1": "organism"}
    for key, output_name in simple.items():
        if key in groups:
            data[output_name] = groups[key][0]
    for values in groups.get("!Sample_characteristics_ch1", []):
        parsed = [v.split(":", 1) if ":" in v else ["value", v] for v in values]
        keys = [v[0].strip() for v in parsed]
        key = max(set(keys), key=keys.count)
        if key not in data:
            data[key] = [v[1].strip() if len(v) > 1 else "" for v in parsed]
    return pd.DataFrame(data, index=range(n))


def read_series_matrix(path):
    frame = pd.read_csv(path, sep="\t", comment="!", compression="gzip", low_memory=False)
    frame = frame.rename(columns={frame.columns[0]: "ID"}).set_index("ID")
    frame.index = frame.index.astype(str)
    return frame.apply(pd.to_numeric, errors="coerce")


def read_platform_table(path, compressed):
    opener = gzip.open if compressed else open
    with opener(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith("!platform_table_begin"):
                header = next(handle).rstrip("\n").split("\t")
                break
        rows = []
        for line in handle:
            if line.startswith("!platform_table_end"):
                break
            rows.append(line.rstrip("\n").split("\t"))
    width = len(header)
    rows = [row[:width] + [""] * (width - len(row)) for row in rows]
    return pd.DataFrame(rows, columns=header)


def write_table(frame, name):
    path = TAB / name
    frame.to_csv(path, index=False)
    print(f"wrote {path.relative_to(ROOT)} ({len(frame)} rows)")


def analyze_gse34673():
    accession = "GSE34673"
    metadata = read_geo_metadata(RAW / f"{accession}_series_matrix.txt.gz")
    expression = read_series_matrix(RAW / f"{accession}_series_matrix.txt.gz")
    assert list(expression.columns) == metadata.GSM.tolist()
    metadata["treatment_group"] = np.where(metadata["treatment"].str.startswith("lipopolysaccharide"), "LPS", "saline")
    metadata["genotype_group"] = metadata["genotype/variation"]
    platform = read_platform_table(RAW / "GPL6246.annot.gz", True)
    probe_genes = {}
    for _, row in platform.iterrows():
        genes = {part.strip() for part in str(row["Gene symbol"]).split("///") if part.strip()}
        probe_genes[str(row["ID"])] = genes
    selected = []
    for gene in FEVER_TARGETS:
        for probe, genes in probe_genes.items():
            if gene in genes and probe in expression.index:
                selected.append((gene, probe))
    results = []
    for gene, probe in selected:
        row = expression.loc[probe]
        wt_lps = metadata.loc[(metadata.genotype_group == "WT") & (metadata.treatment_group == "LPS"), "GSM"].tolist()
        wt_sal = metadata.loc[(metadata.genotype_group == "WT") & (metadata.treatment_group == "saline"), "GSM"].tolist()
        ko_lps = metadata.loc[(metadata.genotype_group == "IL-6 KO") & (metadata.treatment_group == "LPS"), "GSM"].tolist()
        ko_sal = metadata.loc[(metadata.genotype_group == "IL-6 KO") & (metadata.treatment_group == "saline"), "GSM"].tolist()
        wt = welch_test(row[wt_lps], row[wt_sal])
        ko = welch_test(row[ko_lps], row[ko_sal])
        interaction_diff = wt["diff"] - ko["diff"]
        interaction_se2 = wt["se"] ** 2 + ko["se"] ** 2
        interaction_df = interaction_se2 ** 2 / (wt["se"] ** 4 / wt["df"] + ko["se"] ** 4 / ko["df"])
        interaction_t = interaction_diff / np.sqrt(interaction_se2)
        interaction_p = 2 * stats.t.sf(abs(interaction_t), interaction_df)
        interaction_critical = stats.t.ppf(0.975, interaction_df)
        results.append({
            "gene": gene, "probe": probe,
            "WT_n_LPS": wt["n1"], "WT_n_saline": wt["n2"], "WT_diff": wt["diff"], "WT_lo": wt["lo"], "WT_hi": wt["hi"], "WT_p": wt["p"], "WT_df": wt["df"],
            "KO_n_LPS": ko["n1"], "KO_n_saline": ko["n2"], "KO_diff": ko["diff"], "KO_lo": ko["lo"], "KO_hi": ko["hi"], "KO_p": ko["p"], "KO_df": ko["df"],
            "interaction_WT_minus_KO": interaction_diff, "interaction_lo": interaction_diff - interaction_critical * np.sqrt(interaction_se2), "interaction_hi": interaction_diff + interaction_critical * np.sqrt(interaction_se2), "interaction_p": interaction_p,
        })
    result = pd.DataFrame(results)
    result["WT_q_targeted"] = bh_adjust(result.WT_p)
    result["KO_q_targeted"] = bh_adjust(result.KO_p)
    result["interaction_q_targeted"] = bh_adjust(result.interaction_p)
    groups = {
        "WT": (
            metadata.loc[(metadata.genotype_group == "WT") & (metadata.treatment_group == "LPS"), "GSM"].tolist(),
            metadata.loc[(metadata.genotype_group == "WT") & (metadata.treatment_group == "saline"), "GSM"].tolist(),
        ),
        "KO": (
            metadata.loc[(metadata.genotype_group == "IL-6 KO") & (metadata.treatment_group == "LPS"), "GSM"].tolist(),
            metadata.loc[(metadata.genotype_group == "IL-6 KO") & (metadata.treatment_group == "saline"), "GSM"].tolist(),
        ),
    }
    for name, (lps, sal) in groups.items():
        pvalues = welch_pvalues_matrix(expression, lps, sal)
        qvalues = bh_adjust(pvalues)
        qseries = pd.Series(qvalues, index=expression.index)
        result[f"{name}_q_all_{expression.shape[0]}_probes"] = result.probe.map(qseries)
    metadata.to_csv(TAB / f"{accession}_sample_metadata.csv", index=False)
    write_table(result, f"{accession}_targeted_stats.csv")
    print("GSE34673 key rows:")
    cols = ["gene", "probe", "WT_diff", "WT_lo", "WT_hi", "WT_p", "WT_q_targeted", "WT_q_all_28815_probes", "KO_diff", "KO_p", "interaction_p"]
    print(result[result.gene.isin(["Ptgs1", "Ptgs2", "Ptges", "Ptger2", "Ptger4"])][cols].to_string(index=False, float_format=lambda x: f"{x:.6g}"))


def parse_rat_symbols(text):
    symbols = set()
    for record in str(text).split(" /// "):
        fields = [field.strip() for field in record.split(" // ")]
        if len(fields) > 1 and fields[1]:
            symbols.add(fields[1])
    return symbols


def analyze_gse199231():
    accession = "GSE199231"
    metadata = read_geo_metadata(RAW / f"{accession}_series_matrix.txt.gz")
    raw = read_series_matrix(RAW / f"{accession}_series_matrix.txt.gz")
    assert list(raw.columns) == metadata.GSM.tolist()
    expression = np.log2(raw + 1.0)
    platform = read_platform_table(RAW / "GPL19271.soft", False)
    probe_genes = {str(row.ID): parse_rat_symbols(row.gene_assignment) for _, row in platform.iterrows()}
    selected = {}
    for gene in RAT_TARGETS:
        probes = [probe for probe, genes in probe_genes.items() if gene in genes and probe in expression.index]
        selected[gene] = probes
    procedure_labels = {"NaCl_injection": "vehicle", "celecoxib_injection": "celecoxib", "SC-560_injection": "SC560", "indometacin_injection": "indomethacin"}
    within_rows = []
    global_q = {}
    for procedure, label in procedure_labels.items():
        lps_cols = metadata.loc[(metadata.procedure == procedure) & (metadata.injection == "LPS"), "GSM"].tolist()
        sal_cols = metadata.loc[(metadata.procedure == procedure) & (metadata.injection == "NaCl"), "GSM"].tolist()
        if len(lps_cols) >= 2 and len(sal_cols) >= 2:
            all_p = welch_pvalues_matrix(expression, lps_cols, sal_cols)
            global_q[label] = pd.Series(bh_adjust(all_p), index=expression.index)
        for gene, probes in selected.items():
            for probe in probes:
                stats_row = welch_test(expression.loc[probe, lps_cols], expression.loc[probe, sal_cols])
                within_rows.append({"procedure": label, "gene": gene, "probe": probe, **stats_row})
    within = pd.DataFrame(within_rows)
    within["q_targeted_32_tests"] = bh_adjust(within.p)
    within["q_all_36685_probes"] = [global_q[row.procedure].get(row.probe, np.nan) for row in within.itertuples()]
    between_rows = []
    for injection in ["LPS", "NaCl"]:
        vehicle_cols = metadata.loc[(metadata.procedure == "NaCl_injection") & (metadata.injection == injection), "GSM"].tolist()
        for procedure, label in procedure_labels.items():
            if label == "vehicle":
                continue
            drug_cols = metadata.loc[(metadata.procedure == procedure) & (metadata.injection == injection), "GSM"].tolist()
            for gene, probes in selected.items():
                for probe in probes:
                    stats_row = welch_test(expression.loc[probe, drug_cols], expression.loc[probe, vehicle_cols])
                    between_rows.append({"injection": injection, "drug": label, "gene": gene, "probe": probe, **stats_row})
    between = pd.DataFrame(between_rows)
    between["q_targeted_48_tests"] = bh_adjust(between.p)
    metadata.to_csv(TAB / f"{accession}_sample_metadata.csv", index=False)
    write_table(within, f"{accession}_LPS_vs_saline_stats.csv")
    write_table(between, f"{accession}_drug_vs_vehicle_stats.csv")
    print("GSE199231 Ptgs2 within-procedure LPS vs saline:")
    print(within[within.gene == "Ptgs2"][["procedure", "n1", "n2", "diff", "lo", "hi", "p", "q_targeted_32_tests", "q_all_36685_probes"]].to_string(index=False, float_format=lambda x: f"{x:.6g}"))
    print("GSE199231 LPS drug vs vehicle Ptgs2:")
    print(between[(between.injection == "LPS") & (between.gene == "Ptgs2")][["drug", "n1", "n2", "diff", "p", "q_targeted_48_tests"]].to_string(index=False, float_format=lambda x: f"{x:.6g}"))


def analyze_gse120596():
    accession = "GSE120596"
    metadata = read_geo_metadata(RAW / f"{accession}_series_matrix.txt.gz")
    title_to_gsm = dict(zip(metadata.title, metadata.GSM))
    counts = pd.read_csv(RAW / f"{accession}_Unnorm_gene_quant.txt.gz", sep="\t", low_memory=False)
    sample_cols = [c for c in counts.columns if c not in ["geneID", "geneSymbol"]]
    sample_rows = []
    for column in sample_cols:
        match = re.match(r"^(Partial_responder|Full_responder|Placebo)\.(\d+)\.(baseline|post-surgery_[12])$", column)
        if not match:
            raise ValueError(column)
        group_file, subject, timepoint = match.groups()
        title = f"{subject}_{timepoint}"
        gsm = title_to_gsm.get(title, "")
        meta_row = metadata[metadata.GSM == gsm].iloc[0] if gsm else None
        sample_rows.append({
            "column": column, "group_file": group_file, "subject": subject, "timepoint": timepoint,
            "GSM": gsm, "drug": meta_row["drug treatment"] if meta_row is not None else "",
            "response": meta_row["response group"] if meta_row is not None else "",
        })
    samples = pd.DataFrame(sample_rows).set_index("column")
    library_size = counts[sample_cols].sum(axis=0)
    samples["library_size"] = library_size
    samples["passes_5m_filter"] = samples.library_size >= 5_000_000
    target_counts = counts[counts.geneSymbol.isin(PAIN_TARGETS)].groupby("geneSymbol")[sample_cols].sum()
    logcpm = np.log2((target_counts + 0.5) / library_size[sample_cols] * 1_000_000)
    all_logcpm = np.log2((counts[sample_cols] + 0.5) / library_size[sample_cols] * 1_000_000)
    expressed = ((counts[sample_cols] >= 10).sum(axis=1) >= 7).to_numpy()
    all_logcpm = all_logcpm.loc[expressed]
    all_symbols = counts.loc[expressed, "geneSymbol"].to_numpy()
    symbol_index = {}
    for index, symbol in enumerate(all_symbols):
        if symbol not in symbol_index:
            symbol_index[symbol] = index
    paired_rows = []
    for subject in sorted(samples.subject.unique()):
        baseline = samples[(samples.subject == subject) & (samples.timepoint == "baseline") & samples.passes_5m_filter]
        post = samples[(samples.subject == subject) & (samples.timepoint == "post-surgery_1") & samples.passes_5m_filter]
        if len(baseline) != 1 or len(post) != 1:
            continue
        base_col, post_col = baseline.index[0], post.index[0]
        row = {"subject": subject, "baseline_column": base_col, "post1_column": post_col,
               "drug": baseline.iloc[0].drug, "response": baseline.iloc[0].response}
        for gene in PAIN_TARGETS:
            row[gene] = logcpm.loc[gene, post_col] - logcpm.loc[gene, base_col]
        paired_rows.append(row)
    deltas = pd.DataFrame(paired_rows)
    delta_matrix = np.column_stack([
        (all_logcpm[row.post1_column] - all_logcpm[row.baseline_column]).to_numpy()
        for row in deltas.itertuples()
    ])
    surgery_rows = []
    strata = {
        "all_paired": deltas.index,
        "placebo": deltas.index[deltas.drug == "Placebo"],
        "ibuprofen": deltas.index[deltas.drug == "ibuprofen sodium"],
        "ibuprofen_full": deltas.index[(deltas.drug == "ibuprofen sodium") & (deltas.response == "Full responder")],
        "ibuprofen_partial": deltas.index[(deltas.drug == "ibuprofen sodium") & (deltas.response == "Partial responder")],
    }
    for stratum, indices in strata.items():
        subset = deltas.loc[indices]
        for gene in PAIN_TARGETS:
            stat = one_sample_test(subset[gene])
            surgery_rows.append({"stratum": stratum, "gene": gene, **stat})
    surgery = pd.DataFrame(surgery_rows)
    global_q_surgery = {}
    for stratum, indices in strata.items():
        pvalues = one_sample_pvalues_matrix(delta_matrix[:, np.asarray(indices)])
        global_q_surgery[stratum] = bh_adjust(pvalues)
    surgery["q_all_19026_expressed_genes"] = [global_q_surgery[row.stratum][symbol_index[row.gene]] if row.gene in symbol_index else np.nan for row in surgery.itertuples()]
    surgery["q_within_stratum_10_genes"] = np.nan
    for stratum in surgery.stratum.unique():
        mask = surgery.stratum == stratum
        surgery.loc[mask, "q_within_stratum_10_genes"] = bh_adjust(surgery.loc[mask, "p"])
    contrast_rows = []
    contrast_defs = [
        ("ibuprofen_minus_placebo", deltas.drug == "ibuprofen sodium", deltas.drug == "Placebo"),
        ("full_minus_partial_within_ibuprofen", deltas.response == "Full responder", deltas.response == "Partial responder"),
    ]
    for contrast, mask1, mask0 in contrast_defs:
        for gene in PAIN_TARGETS:
            stat = welch_test(deltas.loc[mask1, gene], deltas.loc[mask0, gene])
            contrast_rows.append({"contrast": contrast, "gene": gene, **stat})
    contrasts = pd.DataFrame(contrast_rows)
    global_q_contrasts = {}
    for contrast, mask1, mask0 in contrast_defs:
        pvalues = welch_pvalues_matrix(pd.DataFrame(delta_matrix), np.flatnonzero(mask1), np.flatnonzero(mask0))
        global_q_contrasts[contrast] = bh_adjust(pvalues)
    contrasts["q_all_19026_expressed_genes"] = [global_q_contrasts[row.contrast][symbol_index[row.gene]] if row.gene in symbol_index else np.nan for row in contrasts.itertuples()]
    contrasts["q_within_contrast_10_genes"] = np.nan
    for contrast in contrasts.contrast.unique():
        mask = contrasts.contrast == contrast
        contrasts.loc[mask, "q_within_contrast_10_genes"] = bh_adjust(contrasts.loc[mask, "p"])
    samples.reset_index().to_csv(TAB / f"{accession}_library_sizes.csv", index=False)
    deltas.to_csv(TAB / f"{accession}_paired_deltas.csv", index=False)
    write_table(surgery, f"{accession}_surgery_stats.csv")
    write_table(contrasts, f"{accession}_group_contrasts.csv")
    print(f"GSE120596 samples={len(samples)} pass_5m={int(samples.passes_5m_filter.sum())} paired_subjects={len(deltas)}")
    print("paired counts:", deltas.groupby(["drug", "response"]).size().to_dict())
    print("GSE120596 surgery all paired:")
    print(surgery[(surgery.stratum == "all_paired") & surgery.gene.isin(["PTGS1", "PTGS2", "PTGER2", "IL1B"])][["gene", "n", "mean", "lo", "hi", "p", "q_within_stratum_10_genes", "q_all_19026_expressed_genes"]].to_string(index=False, float_format=lambda x: f"{x:.6g}"))
    print("GSE120596 drug and response contrasts:")
    print(contrasts[contrasts.gene.isin(["PTGS1", "PTGS2"])][["contrast", "gene", "n1", "n2", "diff", "p", "q_within_contrast_10_genes", "q_all_19026_expressed_genes"]].to_string(index=False, float_format=lambda x: f"{x:.6g}"))


def analyze_gse155676():
    series = {}
    file_rows = []
    for path in sorted((RAW / "GSE155676").glob("GSM*.txt.gz")):
        match = re.search(r"_(F\d+|M\d+)_(IN|IP)\.txt\.gz$", path.name)
        if not match:
            continue
        animal, fraction = match.groups()
        frame = pd.read_csv(path, sep=r"\s+", header=None, names=["id", "tpm"])
        frame["tpm"] = pd.to_numeric(frame.tpm, errors="coerce")
        frame = frame[frame.id.str.startswith("ENSMUSG")].dropna(subset=["tpm"])
        frame["symbol"] = frame.id.str.extract(r"^ENSMUSG\d+\.\d+_([^_]+)_", expand=True)
        series[(animal, fraction)] = frame.groupby("symbol").tpm.sum()
        file_rows.append({"file": path.name, "animal": animal, "fraction": fraction, "gene_rows": len(frame), "tpm_sum": frame.tpm.sum()})
    tpm = pd.DataFrame(series).fillna(0.0)
    results = []
    for gene in DRG_TARGETS:
        if gene not in tpm.index:
            continue
        input_values = tpm.loc[gene, [(a, "IN") for a in sorted({k[0] for k in tpm.columns})]]
        ip_values = tpm.loc[gene, [(a, "IP") for a in sorted({k[0] for k in tpm.columns})]]
        testable = max(input_values.mean(), ip_values.mean()) >= 1.0
        differences = []
        for animal in sorted({k[0] for k in tpm.columns}):
            if (animal, "IN") in tpm.columns and (animal, "IP") in tpm.columns:
                differences.append(np.log2(tpm.loc[gene, (animal, "IP")] + 1.0) - np.log2(tpm.loc[gene, (animal, "IN")] + 1.0))
        stat = one_sample_test(differences) if testable else {"n": len(differences), "mean": np.nan, "lo": np.nan, "hi": np.nan, "p": np.nan, "df": np.nan, "se": np.nan}
        results.append({"gene": gene, "testable_mean_TPM_at_least_1": testable, "IN_mean_TPM": input_values.mean(), "IP_mean_TPM": ip_values.mean(), "IN_median_TPM": input_values.median(), "IP_median_TPM": ip_values.median(), **stat})
    result = pd.DataFrame(results)
    result["q_testable_targets"] = bh_adjust(result.p)
    pd.DataFrame(file_rows).to_csv(TAB / "GSE155676_tpm_files.csv", index=False)
    write_table(result, "GSE155676_Nav18_TRAP_stats.csv")
    print("GSE155676 DRG input versus Nav1.8 TRAP:")
    print(result[["gene", "testable_mean_TPM_at_least_1", "IN_mean_TPM", "IP_mean_TPM", "mean", "lo", "hi", "p", "q_testable_targets"]].to_string(index=False, float_format=lambda x: f"{x:.6g}"))


def analyze_gse268585():
    counts = pd.read_csv(RAW / "GSE268585_genecounts_iSN_IS.csv.gz")
    count_columns = [c for c in counts.columns if re.match(r"^T9_|^T35_", c)]
    target = counts[counts.gene_symbol.isin(HUMAN_NEURON_TARGETS)][["gene_symbol", "ensembl_ids"] + count_columns]
    write_table(target, "GSE268585_target_counts.csv")
    grouped = counts.groupby("gene_symbol")[count_columns].sum()
    library = grouped.sum(axis=0)
    logcpm = np.log2((grouped + 0.5) / library * 1_000_000)
    metadata = []
    for column in count_columns:
        batch, treatment, replicate = re.match(r"(T9|T35)_(N2|IS)_(\d)$", column).groups()
        metadata.append({"sample": column, "batch": batch, "treatment": treatment, "replicate": replicate})
    metadata = pd.DataFrame(metadata).set_index("sample")
    design = np.column_stack([np.ones(len(metadata)), (metadata.treatment == "IS").astype(float), (metadata.batch == "T35").astype(float)])
    inverse = np.linalg.pinv(design.T @ design)
    residual_df = len(metadata) - design.shape[1]
    rows = []
    for gene in HUMAN_NEURON_TARGETS:
        if gene not in logcpm.index:
            continue
        nonzero_samples = int((grouped.loc[gene] > 0).sum())
        y = logcpm.loc[gene, metadata.index].to_numpy(dtype=float)
        beta = inverse @ design.T @ y
        residual = y - design @ beta
        sigma2 = (residual @ residual) / residual_df
        standard_error = np.sqrt(np.diag(sigma2 * inverse))
        if nonzero_samples == 0:
            p, lo, hi = np.nan, np.nan, np.nan
        elif standard_error[1] > 0:
            p = 2 * stats.t.sf(abs(beta[1] / standard_error[1]), residual_df)
            critical = stats.t.ppf(0.975, residual_df)
            lo, hi = beta[1] - critical * standard_error[1], beta[1] + critical * standard_error[1]
        else:
            p, lo, hi = np.nan, np.nan, np.nan
        rows.append({"gene": gene, "IS_effect_log2CPM_batch_adjusted": beta[1] if nonzero_samples else np.nan, "SE": standard_error[1] if nonzero_samples else np.nan, "lo": lo, "hi": hi, "p": p, "residual_df": residual_df, "nonzero_samples": nonzero_samples})
    result = pd.DataFrame(rows)
    result["q_testable_targets"] = bh_adjust(result.p)
    write_table(result, "GSE268585_inflammatory_soup_stats.csv")
    print("GSE268585 human iPSC sensory-neuron target counts:")
    print(target[target.gene_symbol.isin(["PTGS1", "PTGS2"])].to_string(index=False))


def analyze_structures():
    parser = PDBParser(QUIET=True)
    entries = ["1EQG", "4PH9", "4RS0"]
    contact_rows = []
    polar_rows = []
    summary_rows = []
    for pdb_id in entries:
        path = RAW / f"{pdb_id}.pdb.gz"
        with gzip.open(path, "rt", errors="replace") as handle:
            header = parse_pdb_header(handle)
        with gzip.open(path, "rt", errors="replace") as handle:
            structure = parser.get_structure(pdb_id, handle)
        model = next(structure.get_models())
        ligand_count = 0
        for chain in model:
            residues = list(chain.get_residues())
            ligands = [r for r in residues if r.get_resname() == "IBP"]
            protein = [r for r in residues if r.id[0] == " "]
            for ligand in ligands:
                ligand_count += 1
                for residue in protein:
                    distances = []
                    for ligand_atom in ligand.get_atoms():
                        for protein_atom in residue.get_atoms():
                            distance = ligand_atom - protein_atom
                            distances.append((distance, ligand_atom, protein_atom))
                    if not distances:
                        continue
                    minimum, ligand_atom, protein_atom = min(distances, key=lambda item: item[0])
                    if minimum <= 5.0:
                        contact_rows.append({"pdb": pdb_id, "chain": chain.id, "ligand_resseq": ligand.id[1], "protein_resname": residue.get_resname(), "protein_resseq": residue.id[1], "min_distance_A": minimum, "closest_ligand_atom": ligand_atom.name, "closest_protein_atom": protein_atom.name})
                    for ligand_atom in ligand.get_atoms():
                        if ligand_atom.element != "O":
                            continue
                        for protein_atom in residue.get_atoms():
                            if protein_atom.element not in {"N", "O"}:
                                continue
                            distance = ligand_atom - protein_atom
                            if distance <= 3.5:
                                polar_rows.append({"pdb": pdb_id, "chain": chain.id, "ligand_resseq": ligand.id[1], "ligand_atom": ligand_atom.name, "protein_resname": residue.get_resname(), "protein_resseq": residue.id[1], "protein_atom": protein_atom.name, "distance_A": distance})
        summary_rows.append({"pdb": pdb_id, "title": header.get("name", ""), "resolution_A": header.get("resolution", np.nan), "ibuprofen_copies": ligand_count})
    contacts = pd.DataFrame(contact_rows)
    polar = pd.DataFrame(polar_rows).drop_duplicates()
    summary = pd.DataFrame(summary_rows)
    write_table(summary, "ibuprofen_structure_summary.csv")
    write_table(contacts, "ibuprofen_cox_contacts.csv")
    write_table(polar, "ibuprofen_cox_polar_contacts.csv")
    print("Structure summary:")
    print(summary.to_string(index=False))
    print("Ibuprofen oxygen contacts to Arg/Tyr:")
    key_polar = polar[((polar.protein_resname == "ARG") & polar.protein_atom.isin(["NE", "NH1", "NH2"])) | ((polar.protein_resname == "TYR") & (polar.protein_atom == "OH"))]
    print(key_polar.to_string(index=False, float_format=lambda x: f"{x:.4f}"))


def analyze_toxcast():
    records = json.load(open(RAW / "toxcast" / "ibu_bioactivity_all.json"))["_embedded"]["Bioactivity"]
    pge2 = [r for r in records if r.get("aeid") == 290]
    assert len(pge2) == 1
    record = pge2[0]
    concentrations = [float(x) for x in record["logcAgg"].split("|")]
    responses = [float(x) for x in record["respAgg"].split("|")]
    curve = pd.DataFrame({"concentration": concentrations, "response_log10_fold_induction": responses}).sort_values("concentration")
    curve["dtxsid"] = record["dtxsid"]
    curve["m4id"] = record["m4Id"]
    write_table(curve, "toxcast_bs k_lps_pge2_curve.csv".replace(" ", ""))
    fit = record["mc5Param"]
    summary = pd.DataFrame([{
        "aeid": 290, "endpoint": record["assayComponentEndpNm"], "dtxsid": record["dtxsid"], "m4id": record["m4Id"],
        "nconc": record["nconc"], "npts": record["npts"], "concentration_min": record["logcMin"], "concentration_max": record["logcMax"],
        "hitcall": record["hitcall"], "model": record["modl"], "ac50": fit["ac50"], "hill_top": fit["top"], "hill_slope": fit["p"],
        "rmse": fit["rmse"], "response_min": record["respMin"], "response_max": record["mc4RespMax"], "flag": record["flag"],
    }])
    write_table(summary, "toxcast_ibuprofen_pge2_summary.csv")
    bsk = pd.DataFrame([r for r in records if r.get("assayName") == "BSK_LPS"])
    bsk_table = bsk[["aeid", "assayComponentEndpNm", "hitcall", "normalizedDataTypCd", "respMin", "mc4RespMax", "nconc", "nrep", "flag"]].sort_values("aeid")
    write_table(bsk_table, "toxcast_bsk_lps_endpoints.csv")
    annotations = pd.read_excel(RAW / "toxcast" / "assay_annotations.xlsx", sheet_name="annotations_combined")
    targets = pd.read_excel(RAW / "toxcast" / "assay_target_mappings.xlsx")
    cox = targets[targets.official_symbol.astype(str).isin(["PTGS1", "PTGS2"])][["aeid", "assay_component_endpoint_name.x", "official_symbol", "ncbi_taxon_id"]].drop_duplicates()
    details = json.load(open(RAW / "toxcast" / "ibu_assay_details.json"))["_embedded"]["Bioactivity"]
    ibu_names = {r["assayComponentEndpointName"] for r in details}
    cox["ibuprofen_assay_detail_present"] = cox["assay_component_endpoint_name.x"].isin(ibu_names)
    xlsx_counts = {}
    for aeid in cox.aeid:
        path = RAW / "toxcast" / "xlsx" / f"aeid{aeid}.xlsx"
        if not path.exists():
            xlsx_counts[aeid] = np.nan
            continue
        results = pd.read_excel(path, sheet_name="Results")
        url_columns = [column for column in results.columns if "URL" in column.upper()]
        mask = pd.Series(False, index=results.index)
        for column in url_columns:
            mask = mask | results[column].astype(str).str.contains("DTXSID5020732", na=False)
        xlsx_counts[aeid] = int(mask.sum())
    cox["xlsx_ibuprofen_rows"] = cox.aeid.map(xlsx_counts)
    cox = cox.rename(columns={"assay_component_endpoint_name.x": "endpoint", "ncbi_taxon_id": "taxon_id"})
    write_table(cox, "toxcast_cox_endpoint_coverage.csv")
    print("ToxCast PGE2 summary:")
    print(summary.drop(columns=["flag"]).to_string(index=False))
    print("flag:", record["flag"])
    print("BSK_LPS hitcalls:")
    print(bsk_table[["aeid", "assayComponentEndpNm", "hitcall"]].to_string(index=False))
    print("COX biochemical endpoint coverage:")
    print(cox.to_string(index=False))


def write_manifest():
    paths = [
        RAW / "GSE34673_series_matrix.txt.gz", RAW / "GPL6246.annot.gz",
        RAW / "GSE199231_series_matrix.txt.gz", RAW / "GPL19271.soft",
        RAW / "GSE120596_series_matrix.txt.gz", RAW / "GSE120596_Unnorm_gene_quant.txt.gz",
        RAW / "GSE155676_series_matrix.txt.gz", RAW / "GSE268585_series_matrix.txt.gz", RAW / "GSE268585_genecounts_iSN_IS.csv.gz",
        RAW / "1EQG.pdb.gz", RAW / "4PH9.pdb.gz", RAW / "4RS0.pdb.gz",
        RAW / "toxcast" / "ibu_bioactivity_all.json", RAW / "toxcast" / "ibu_assay_details.json",
        RAW / "toxcast" / "assay_annotations.xlsx", RAW / "toxcast" / "assay_target_mappings.xlsx",
        RAW / "toxcast" / "xlsx" / "aeid583.xlsx", RAW / "toxcast" / "xlsx" / "aeid585.xlsx", RAW / "toxcast" / "xlsx" / "aeid2612.xlsx",
    ]
    paths.extend(sorted((RAW / "GSE155676").glob("GSM*.txt.gz")))
    rows = []
    for path in paths:
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        rows.append({"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": digest})
    pd.DataFrame(rows).to_csv(TAB / "input_manifest.csv", index=False)
    print(f"wrote {len(rows)} input hashes")


if __name__ == "__main__":
    analyze_gse34673()
    analyze_gse199231()
    analyze_gse120596()
    analyze_gse155676()
    analyze_gse268585()
    analyze_structures()
    analyze_toxcast()
    write_manifest()
    print("analysis complete")
