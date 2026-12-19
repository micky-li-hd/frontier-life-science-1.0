#!/usr/bin/env python3
import csv
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats


sys.path.insert(0, "/app/analysis/scripts")
from analyze_gse43292 import read_series_matrix  # noqa: E402

ROOT = Path("/app")
MATRIX = ROOT / "data/raw/expression/geo/GSE100927_series_matrix.txt.gz"
PLATFORM_SOFT = ROOT / "data/raw/expression/platforms/GPL17077_family.soft.gz"
OUT = ROOT / "analysis/tables"
LOG = ROOT / "analysis/logs/gse100927_artery_case_control.log"


def read_platform(path):
    records = []
    with gzip.open(path, "rt", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", quotechar='"')
        for row in reader:
            if row and row[0] == "!platform_table_begin":
                header = next(row for row in reader if row)
                break
        idx_id = header.index("ID")
        idx_symbol = header.index("GENE_SYMBOL")
        for row in reader:
            if not row or row[0].startswith("!platform_table_end"):
                break
            if len(row) <= max(idx_id, idx_symbol):
                continue
            symbols = {x.strip() for x in row[idx_symbol].split("///") if x.strip()}
            records.append({"probe_id": row[idx_id], "symbols": ";".join(sorted(symbols))})
    mapping = pd.DataFrame(records)
    mapping.to_csv(OUT / "gpl17077_probe_gene_symbols.tsv", sep="\t", index=False)
    return {r.probe_id: set(r.symbols.split(";")) if r.symbols else set() for r in mapping.itertuples()}


def main():
    metadata, repeated, expr = read_series_matrix(MATRIX)
    sources = metadata["!Sample_source_name_ch1"]
    gsms = metadata["!Sample_geo_accession"]
    titles = metadata["!Sample_title"]
    gender_rows = [row for row in repeated.get("!Sample_characteristics_ch1", []) if any(x.startswith("gender:") for x in row)]
    genders = [x.split(":", 1)[1].strip() for x in gender_rows[0]] if gender_rows else ["NA"] * len(gsms)
    rows = []
    for gsm, title, source, gender in zip(gsms, titles, sources, genders):
        low = source.lower()
        disease = "Atherosclerotic" if low.startswith("atherosclerotic") else "Control" if low.startswith("control") else None
        territory = next((x for x in ["carotid", "femoral", "infra-popliteal"] if x in low), None)
        assert disease and territory, source
        rows.append({"gsm": gsm, "title": title, "source": source, "gender": gender, "disease": disease, "territory": territory})
    samples = pd.DataFrame(rows)
    samples["atherosclerotic"] = (samples.disease == "Atherosclerotic").astype(int)
    assert len(samples) == expr.shape[1] == 104
    samples.to_csv(OUT / "gse100927_sample_metadata.tsv", sep="\t", index=False)
    probe_symbols = read_platform(PLATFORM_SOFT)
    acl_probes = [p for p, symbols in probe_symbols.items() if "ACLY" in symbols and p in expr.index]

    model_rows = []
    stratified_rows = []
    for probe in acl_probes:
        data = samples.copy()
        data["expression"] = expr.loc[probe, data.gsm].to_numpy()
        formula = "expression ~ atherosclerotic + C(territory)"
        if data.gender.nunique(dropna=True) > 1:
            formula += " + C(gender)"
        fit = smf.ols(formula, data=data).fit(cov_type="HC3")
        ci = fit.conf_int().loc["atherosclerotic"]
        model_rows.append({
            "probe_id": probe,
            "formula": formula,
            "n": int(fit.nobs),
            "disease_coefficient": fit.params["atherosclerotic"],
            "HC3_se": fit.bse["atherosclerotic"],
            "HC3_p": fit.pvalues["atherosclerotic"],
            "ci95_low": ci[0],
            "ci95_high": ci[1],
            "r_squared": fit.rsquared,
        })
        for territory, group in data.groupby("territory"):
            case = group.loc[group.atherosclerotic == 1, "expression"]
            control = group.loc[group.atherosclerotic == 0, "expression"]
            test = stats.ttest_ind(case, control, equal_var=False)
            stratified_rows.append({
                "probe_id": probe, "territory": territory,
                "n_atherosclerotic": len(case), "n_control": len(control),
                "mean_atherosclerotic": case.mean(), "mean_control": control.mean(),
                "difference_matrix_units": case.mean() - control.mean(),
                "welch_p": test.pvalue,
            })
    models = pd.DataFrame(model_rows)
    models.to_csv(OUT / "gse100927_acly_adjusted_models.tsv", sep="\t", index=False)
    stratified = pd.DataFrame(stratified_rows)
    stratified.to_csv(OUT / "gse100927_acly_stratified.tsv", sep="\t", index=False)

    lines = [
        f"GEO GSE100927: {len(samples)} samples",
        samples.groupby(["territory", "disease"]).size().to_string(),
        f"genders: {samples.gender.value_counts().to_dict()}",
        f"Matrix range: {expr.to_numpy().min():.3f} to {expr.to_numpy().max():.3f}; processing text does not explicitly state log2, so coefficients are in submitted normalized matrix units.",
        f"Platform mapping rows: {len(probe_symbols)}; ACLY probes: {acl_probes}",
        "",
        "ADJUSTED ACLY MODELS (HC3 robust SE; disease coefficient Atherosclerotic minus Control)",
        models.to_string(index=False, float_format=lambda x: f"{x:.6g}"),
        "",
        "WITHIN-TERRITORY UNADJUSTED ACLY DIFFERENCES",
        stratified.to_string(index=False, float_format=lambda x: f"{x:.6g}"),
    ]
    LOG.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
