#!/usr/bin/env python3
import csv
import gzip
import io
import json
import re
import tarfile

import numpy as np
import pandas as pd
from scipy import stats

from bulk_analysis import DATA, OUT, fit_ols, read_series


MARKERS = ["COL1A1", "COL1A2", "COL3A1", "FN1", "ACTA2", "TAGLN", "POSTN"]


def normalize_counts(counts):
    counts = counts.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    positive = (counts > 0).all(axis=1)
    log_geometric_means = np.log(counts.loc[positive]).mean(axis=1)
    log_ratios = np.log(counts.loc[positive]).sub(log_geometric_means, axis=0)
    size_factors = np.exp(log_ratios.median(axis=0))
    normalized = counts.div(size_factors, axis=1)
    log_expression = np.log2(normalized + 1.0)
    details = {
        "genes_used_for_size_factors": int(positive.sum()),
        "size_factors": {key: float(value) for key, value in size_factors.items()},
    }
    return log_expression, details


def compare_groups(expression, condition, case, control):
    case_samples = list(condition.index[condition == case])
    control_samples = list(condition.index[condition == control])
    case_values = expression.loc["TNIK", case_samples].to_numpy(dtype=float)
    control_values = expression.loc["TNIK", control_samples].to_numpy(dtype=float)
    welch = stats.ttest_ind(case_values, control_values, equal_var=False)
    mannwhitney = stats.mannwhitneyu(case_values, control_values)
    result = {
        "case": case,
        "control": control,
        "case_n": len(case_samples),
        "control_n": len(control_samples),
        "case_mean": float(case_values.mean()),
        "control_mean": float(control_values.mean()),
        "difference_log2": float(case_values.mean() - control_values.mean()),
        "welch_p": float(welch.pvalue),
        "mannwhitney_p": float(mannwhitney.pvalue),
    }
    marker_results = {}
    for marker in MARKERS:
        if marker not in expression.index:
            continue
        case_marker = expression.loc[marker, case_samples].to_numpy(dtype=float)
        control_marker = expression.loc[marker, control_samples].to_numpy(dtype=float)
        test = stats.ttest_ind(case_marker, control_marker, equal_var=False)
        marker_results[marker] = {
            "difference_log2": float(case_marker.mean() - control_marker.mean()),
            "welch_p": float(test.pvalue),
        }
    result["markers"] = marker_results
    return result


def score_association(expression, samples):
    available = [marker for marker in MARKERS if marker in expression.index]
    marker_expression = expression.loc[available, samples]
    z_scores = marker_expression.sub(marker_expression.mean(axis=1), axis=0).div(
        marker_expression.std(axis=1, ddof=1).replace(0, np.nan), axis=0
    )
    score = z_scores.mean(axis=0)
    tnik = expression.loc["TNIK", samples]
    pearson = stats.pearsonr(tnik, score)
    spearman = stats.spearmanr(tnik, score)
    mean_log_score = marker_expression.mean(axis=0)
    pearson_meanlog = stats.pearsonr(tnik, mean_log_score)
    spearman_meanlog = stats.spearmanr(tnik, mean_log_score)
    return {
        "markers": available,
        "n": len(samples),
        "zscore_pearson_r": float(pearson.statistic),
        "zscore_pearson_p": float(pearson.pvalue),
        "zscore_spearman_rho": float(spearman.statistic),
        "zscore_spearman_p": float(spearman.pvalue),
        "meanlog_pearson_r": float(pearson_meanlog.statistic),
        "meanlog_pearson_p": float(pearson_meanlog.pvalue),
        "meanlog_spearman_rho": float(spearman_meanlog.statistic),
        "meanlog_spearman_p": float(spearman_meanlog.pvalue),
    }


def save_selected(expression, condition, path):
    rows = []
    for sample in expression.columns:
        row = {"sample": sample, "condition": condition.get(sample, "unassigned")}
        for gene in ["TNIK"] + MARKERS:
            if gene in expression.index:
                row[gene] = float(expression.loc[gene, sample])
        rows.append(row)
    pd.DataFrame(rows).to_csv(path, index=False)


def analyze_gse301181():
    raw_table = pd.read_csv(
        DATA / "GSE301181_raw_counts_All_Samples.txt.gz", sep="\t", low_memory=False
    )
    raw_table = raw_table.dropna(subset=["Gene_Symbol"])
    counts = raw_table.groupby("Gene_Symbol")[raw_table.columns[10:]].sum()
    _, _, titles, _ = read_series(DATA / "GSE301181_series_matrix.txt.gz")
    counts = counts[[title for title in titles.values if title in counts.columns]]
    condition = pd.Series(
        {sample: "IPF" if sample.startswith("IPF") else "control" for sample in counts.columns}
    )
    expression, normalization = normalize_counts(counts)
    expression = expression.rename(index={"ENSG00000154310": "TNIK"})
    ipf_samples = list(condition.index[condition == "IPF"])
    result = {
        "all_libraries": compare_groups(expression, condition, "IPF", "control"),
        "within_IPF_score": score_association(expression, ipf_samples),
        "normalization": normalization,
    }
    subject = pd.Series({sample: sample.rsplit("_", 1)[-1] for sample in counts.columns})
    duplicated = subject[subject.duplicated(keep=False)]
    result["shared_suffixes"] = {
        key: list(duplicated[duplicated == key].index) for key in duplicated.unique()
    }
    subject_counts = counts.T.groupby(subject).sum().T
    subject_condition = condition.groupby(subject).first()
    subject_expression, subject_normalization = normalize_counts(subject_counts)
    subject_ipf = list(subject_condition.index[subject_condition == "IPF"])
    result["suffix_collapsed"] = compare_groups(subject_expression, subject_condition, "IPF", "control")
    result["suffix_collapsed"]["within_IPF_score"] = score_association(subject_expression, subject_ipf)
    result["suffix_collapsed"]["normalization"] = subject_normalization
    save_selected(expression, condition, OUT / "GSE301181_selected_expression.csv")
    return result


def analyze_gse185492():
    matrices = []
    for group in ["IPF", "CTR"]:
        matrices.append(pd.read_csv(DATA / f"GSE185492_rawcounts_{group}.csv.gz", index_col=0))
    counts = pd.concat(matrices, axis=1)
    counts = counts.loc[:, ~counts.columns.duplicated()]
    condition = pd.Series(
        {sample: "IPF" if sample.startswith("IPF") else "control" for sample in counts.columns}
    )
    expression, normalization = normalize_counts(counts)
    expression = expression.rename(index={"ENSG00000154310": "TNIK"})
    donor = pd.Series(
        {sample: re.sub(r"_sorted\.bam$", "", sample).split("_")[-1] for sample in counts.columns}
    )
    region = pd.Series({sample: sample.split("_")[1] for sample in counts.columns})
    donor_key = condition + "_donor" + donor
    donor_counts = counts.T.groupby(donor_key).sum().T
    donor_condition = pd.Series(
        {sample: sample.split("_")[0] for sample in donor_counts.columns}
    ).replace({"IPF": "IPF", "CTR": "control"})
    donor_expression, donor_normalization = normalize_counts(donor_counts)
    donor_expression = donor_expression.rename(index={"ENSG00000154310": "TNIK"})
    result = {
        "donor_pseudobulk": compare_groups(donor_expression, donor_condition, "IPF", "control"),
        "library_level": compare_groups(expression, condition, "IPF", "control"),
        "normalization": donor_normalization,
        "regions": {},
    }
    for region_name in sorted(region.unique()):
        samples = list(region.index[region == region_name])
        result["regions"][region_name] = compare_groups(
            expression[samples], condition.loc[samples], "IPF", "control"
        )
    save_selected(donor_expression, donor_condition, OUT / "GSE185492_donor_expression.csv")
    return result


def analyze_gse180415():
    sample_matrices = {}
    sample_groups = {}
    with tarfile.open(DATA / "GSE180415_RAW.tar") as archive:
        for member in archive.getmembers():
            match = re.match(r"(GSM\d+)_(IPF|Healthy)_S\d+\.count\.txt\.gz$", member.name)
            if not match:
                continue
            extracted = archive.extractfile(member)
            table = pd.read_csv(io.BytesIO(gzip.decompress(extracted.read())), sep="\t")
            table.columns = ["ensembl", "count"]
            table["ensembl"] = table["ensembl"].str.split(".").str[0]
            sample_matrices[match.group(1)] = table.set_index("ensembl")["count"]
            sample_groups[match.group(1)] = "IPF" if match.group(2) == "IPF" else "control"
    counts = pd.DataFrame(sample_matrices)
    condition = pd.Series(sample_groups)
    expression, normalization = normalize_counts(counts)
    expression = expression.rename(index={"ENSG00000154310": "TNIK"})
    assert "TNIK" in expression.index or "ENSG00000154310" in expression.index
    expression = expression.rename(index={"ENSG00000154310": "TNIK"})
    result = compare_groups(expression, condition, "IPF", "control")
    result["normalization"] = normalization
    result["note"] = "Supplied files contain Ensembl IDs only; marker-gene tests are not applicable."
    save_selected(expression, condition, OUT / "GSE180415_selected_expression.csv")
    return result


def analyze_gse293962():
    counts = pd.read_csv(DATA / "GSE293962_genes.count.matrix.csv.gz", index_col=0)
    _, meta, titles, _ = read_series(DATA / "GSE293962_series_matrix.txt.gz")
    treatment_by_title = {titles.loc[gsm]: meta.loc[gsm, "treatment"] for gsm in titles.index}
    treatments = pd.Series({sample: treatment_by_title.get(sample) for sample in counts.columns})
    keep = treatments.isin(["Control", "Ad-TGFβ1"])
    expression_all, normalization = normalize_counts(counts)
    treatments = treatments.loc[keep].replace({"Ad-TGFβ1": "TGFB1", "Control": "control"})
    expression = expression_all.loc[:, keep]
    expression = expression.rename(index={"ENSG00000154310": "TNIK"})
    tgf_samples = list(treatments.index[treatments == "TGFB1"])
    result = compare_groups(expression, treatments, "TGFB1", "control")
    result["score_association_all_selected"] = score_association(expression, list(expression.columns))
    result["score_association_TGFB1_only"] = score_association(expression, tgf_samples)
    result["normalization"] = normalization
    save_selected(expression, treatments, OUT / "GSE293962_selected_expression.csv")
    return result


def analyze_gse53845():
    expression, meta, _, gsms = read_series(DATA / "GSE53845_series_matrix.txt.gz")
    probe_symbols = {}
    with gzip.open(DATA / "GPL6480.annot.gz", "rt", errors="replace") as annotation:
        for line in annotation:
            if line.startswith("!platform_table_begin"):
                break
        reader = csv.reader(annotation, delimiter="\t")
        header = next(reader)
        symbol_index = header.index("Gene symbol")
        for row in reader:
            if len(row) > symbol_index and row[symbol_index] == "TNIK":
                probe_symbols[row[0]] = row[symbol_index]
    probes = [probe for probe in probe_symbols if probe in expression.index]
    assert len(probes) == 2, probes
    tnik = expression.loc[probes].mean(axis=0)
    condition = meta["diagnosis"].replace({"IPF": "IPF", "control": "control"})
    use = condition.isin(["IPF", "control"])
    ipf_samples = list(meta.index[condition == "IPF"])
    control_samples = list(meta.index[condition == "control"])
    ipf_values = tnik.loc[ipf_samples].to_numpy()
    control_values = tnik.loc[control_samples].to_numpy()
    welch = stats.ttest_ind(ipf_values, control_values, equal_var=False)
    mannwhitney = stats.mannwhitneyu(ipf_values, control_values)
    design = pd.DataFrame(index=meta.index[use])
    design["Intercept"] = 1.0
    design["IPF"] = (condition.loc[use] == "IPF").astype(float)
    design = pd.concat(
        [design, pd.get_dummies(meta.loc[use, "gender"], prefix="sex", drop_first=True, dtype=float)],
        axis=1,
    ).astype(float)
    adjusted = fit_ols(tnik.loc[use].to_numpy(), design, "IPF")
    result = {
        "probes": probes,
        "ipf_n": len(ipf_samples),
        "control_n": len(control_samples),
        "ipf_mean": float(ipf_values.mean()),
        "control_mean": float(control_values.mean()),
        "difference": float(ipf_values.mean() - control_values.mean()),
        "welch_p": float(welch.pvalue),
        "mannwhitney_p": float(mannwhitney.pvalue),
        "sex_adjusted_IPF": adjusted,
    }
    source_use = [
        sample for sample in ipf_samples if meta.loc[sample, "source"] in ["biopsy", "transplant"]
    ]
    source_design = pd.DataFrame(index=source_use)
    source_design["Intercept"] = 1.0
    source_design["transplant"] = (meta.loc[source_use, "source"] == "transplant").astype(float)
    source_design = pd.concat(
        [source_design, pd.get_dummies(meta.loc[source_use, "gender"], prefix="sex", drop_first=True, dtype=float)],
        axis=1,
    ).astype(float)
    result["transplant_vs_biopsy_IPF"] = fit_ols(
        tnik.loc[source_use].to_numpy(), source_design, "transplant"
    )
    result["transplant_vs_biopsy_IPF"]["n_biopsy"] = int(
        (meta.loc[source_use, "source"] == "biopsy").sum()
    )
    result["transplant_vs_biopsy_IPF"]["n_transplant"] = int(
        (meta.loc[source_use, "source"] == "transplant").sum()
    )
    sample_table = pd.DataFrame(
        {
            "gsm": gsms,
            "diagnosis": condition.reindex(gsms).to_numpy(),
            "source": meta["source"].reindex(gsms).to_numpy(),
            "sex": meta["gender"].reindex(gsms).to_numpy(),
            "TNIK_mean_probes": tnik.reindex(gsms).to_numpy(),
        }
    )
    sample_table.to_csv(OUT / "GSE53845_tnik_samples.csv", index=False)
    return result


if __name__ == "__main__":
    results = {
        "GSE301181": analyze_gse301181(),
        "GSE185492": analyze_gse185492(),
        "GSE180415": analyze_gse180415(),
        "GSE293962": analyze_gse293962(),
        "GSE53845": analyze_gse53845(),
    }
    with open(OUT / "fibroblast_and_cohort_results.json", "w") as output_file:
        json.dump(results, output_file, indent=2)
    summary = {
        accession: {key: value for key, value in result.items() if key not in ["normalization", "markers"]}
        for accession, result in results.items()
    }
    print(json.dumps(summary, indent=2))
