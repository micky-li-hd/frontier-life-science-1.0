#!/usr/bin/env python3
"""Recompute cardiac-fiber force and calcium sensitivity from raw pCa measurements."""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import wilcoxon, ttest_rel, t as student_t

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "figshare_27214230"
OUT = ROOT / "analysis" / "tables"
df = pd.read_excel(RAW / "Donor_Mava_Isometric_Force_pCa.xlsx", sheet_name="Sheet1")
df = df.loc[:, ~df.columns.str.startswith("Unnamed")]
df = df[df["Fiber"].notna()].copy()
df = df.rename(columns={" SL": "SL", "Active Tension (kPa)": "active_kpa",
                        "Absolute Tension (kPa)": "absolute_kpa", "Norm. pCa Tension": "norm_original",
                        "Patient ID": "donor", "Fiber": "fiber", "Treatment": "treatment",
                        "Fiber Quality": "quality", "pCa": "pca",
                        "Heart condition": "heart_condition",
                        "Cardiomyopathy Type": "cardiomyopathy_type"})
df["drug"] = np.where(df.treatment.str.contains("Mavacamten", case=False), "mavacamten", "control")
df = df[(df.quality == 1) & (df.Temperature == 37) & (df["ATP (mM)"] == 5)
        & (df["Pi (mM)"] == 0.3)].copy()
passive = df[np.isclose(df.pca, 8.0)][["donor", "fiber", "absolute_kpa"]].rename(
    columns={"absolute_kpa": "passive_kpa"})
assert len(passive) == df.fiber.nunique()
df = df.merge(passive, on=["donor", "fiber"], how="left", validate="many_to_one")
reconstruction_error = (df.absolute_kpa - df.passive_kpa - df.active_kpa).abs()
print("active-force reconstruction max |error| kPa:", float(reconstruction_error.max()))
summary_reconstruction = {"active_reconstruction_max_error_kpa": float(reconstruction_error.max()),
                          "active_reconstruction_mean_error_kpa": float(reconstruction_error.mean())}
df["active_kpa"] = df.absolute_kpa - df.passive_kpa

treatment_labels = sorted(df.treatment.astype(str).unique())
mava_concentrations = sorted({
    float(value) for label in treatment_labels if "mavacamten" in label.lower()
    for value in re.findall(r"([0-9]+(?:\.[0-9]+)?)\s*[µμ]M", label)
})
heart_conditions = sorted(df.heart_condition.dropna().astype(str).unique())
cardiomyopathy_types = sorted(df.cardiomyopathy_type.dropna().astype(str).unique())
sarcomere_lengths = sorted(float(x) for x in df.SL.unique())
pca_values = sorted(float(x) for x in df.pca.unique())
print("treatment labels:", treatment_labels)
print("mavacamten concentrations uM:", mava_concentrations)
print("heart conditions:", heart_conditions, "cardiomyopathy types:", cardiomyopathy_types)
print("sarcomere lengths:", sarcomere_lengths, "pCa values:", pca_values)

def hill(pca, fmax, pca50, hill_n):
    return fmax / (1.0 + 10.0 ** (hill_n * (pca - pca50)))

def fit_fiber(group):
    group = group.sort_values("pca")
    pca = group.pca.to_numpy(float)
    force = group.active_kpa.to_numpy(float)
    fmax0 = max(float(np.max(force)), 1.0)
    half = fmax0 / 2
    below = np.where(force <= half)[0]
    pca500 = float(pca[below[0]]) if len(below) else 5.2
    def residual(params):
        return hill(pca, *params) - force
    fit = least_squares(residual, [fmax0, pca500, 5.0],
                        bounds=([0.1, 4.5, 0.5], [max(100.0, fmax0 * 3), 6.5, 15.0]),
                        max_nfev=20000)
    fmax, pca50, hill_n = fit.x
    predicted = hill(pca, *fit.x)
    ss_res = float(np.sum((force - predicted) ** 2))
    ss_tot = float(np.sum((force - force.mean()) ** 2))
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
    max_i = int(np.argmax(force))
    at45 = group.loc[np.isclose(group.pca, 4.5), "active_kpa"]
    at54 = group.loc[np.isclose(group.pca, 5.4), "active_kpa"]
    at56 = group.loc[np.isclose(group.pca, 5.6), "active_kpa"]
    return pd.Series({
        "n_points": len(group), "fmax_fit_kpa": fmax, "pca50_fit": pca50,
        "hill_n_fit": hill_n, "fit_r2": r2, "fmax_observed_kpa": float(force[max_i]),
        "pca_at_fmax_observed": float(pca[max_i]), "force_pca45_kpa": float(at45.iloc[0]) if len(at45) else np.nan,
        "force_pca54_kpa": float(at54.iloc[0]) if len(at54) else np.nan,
        "force_pca56_kpa": float(at56.iloc[0]) if len(at56) else np.nan,
        "absolute_max_kpa": float(group.absolute_kpa.max()),
    })

fits = df.groupby(["donor", "fiber", "drug", "SL"], sort=True).apply(fit_fiber, include_groups=False).reset_index()
fits.to_csv(OUT / "force_fiber_fits.tsv", sep="\t", index=False)
print("fibers", len(fits), "donors", fits.donor.nunique())
print("fit R2 median/min", fits.fit_r2.median(), fits.fit_r2.min())
print("pCa50 range", fits.pca50_fit.min(), fits.pca50_fit.max())
print("fiber counts by donor/SL/drug")
print(fits.groupby(["donor", "SL", "drug"]).size().unstack(fill_value=0).to_string())

# Fiber-level descriptive statistics, not used for biological p-values.
print("\nfiber-level summaries (mean +/- SD)")
print(fits.groupby(["SL", "drug"])[["fmax_fit_kpa", "fmax_observed_kpa", "force_pca45_kpa",
                                   "pca50_fit", "hill_n_fit"]].agg(["mean", "std", "count"]).round(4).to_string())

# Average fibers within donor x SL x drug, then pair treatment means within donor x SL.
cell = fits.groupby(["donor", "SL", "drug"])[["fmax_fit_kpa", "fmax_observed_kpa",
                                               "force_pca45_kpa", "force_pca54_kpa",
                                               "force_pca56_kpa", "pca50_fit", "hill_n_fit"]].mean().reset_index()
cell.to_csv(OUT / "force_donor_sl_means.tsv", sep="\t", index=False)

metrics = ["fmax_fit_kpa", "fmax_observed_kpa", "force_pca45_kpa", "force_pca54_kpa",
           "force_pca56_kpa", "pca50_fit", "hill_n_fit"]
summary = {"n_fibers": int(len(fits)), "n_donors": int(fits.donor.nunique()),
           "n_mava_fibers": int((fits.drug == "mavacamten").sum()),
           "n_control_fibers": int((fits.drug == "control").sum()),
           "treatment_labels": treatment_labels,
           "mava_concentrations_uM": mava_concentrations,
           "heart_conditions": heart_conditions,
           "cardiomyopathy_types": cardiomyopathy_types,
           "sarcomere_lengths_um": sarcomere_lengths,
           "pca_values": pca_values,
           "pca_points_per_fiber": sorted(int(x) for x in fits.n_points.unique()),
           "fit_r2_median": float(fits.fit_r2.median()), "fit_r2_min": float(fits.fit_r2.min()),
           "by_sl": {}, "donor_level": {}}

for sl in sorted(fits.SL.unique()):
    wide = cell[cell.SL == sl].pivot(index="donor", columns="drug", values=metrics)
    result = {}
    print(f"\nSL={sl} donor-paired differences (mavacamten-control)")
    for metric in metrics:
        pair = wide[metric].dropna()
        delta = pair["mavacamten"] - pair["control"]
        rel = delta / pair["control"] * 100
        try:
            p_wilcox = float(wilcoxon(pair["mavacamten"], pair["control"]).pvalue)
        except Exception:
            p_wilcox = None
        p_t = float(ttest_rel(pair["mavacamten"], pair["control"]).pvalue)
        result[metric] = {
            "n_donor_pairs": int(len(pair)), "control_mean": float(pair["control"].mean()),
            "mava_mean": float(pair["mavacamten"].mean()), "mean_delta": float(delta.mean()),
            "median_delta": float(delta.median()), "mean_percent_delta": float(rel.mean()),
            "median_percent_delta": float(rel.median()), "wilcoxon_p": p_wilcox, "paired_t_p": p_t,
            "donor_deltas": {str(k): float(v) for k, v in delta.items()},
        }
        print(f"  {metric}: control {pair['control'].mean():.4g}, mava {pair['mavacamten'].mean():.4g}, "
              f"mean delta {delta.mean():.4g}, mean % delta {rel.mean():.2f}%, "
              f"Wilcoxon p={p_wilcox:.4g}, paired t p={p_t:.4g}")
    summary["by_sl"][str(sl)] = result

# Average the two SL-specific treatment effects within each donor before testing n=6 donors.
donor_effects = []
for donor, sub in cell.groupby("donor"):
    row = {"donor": donor}
    for metric in metrics:
        piv = sub.pivot(index="SL", columns="drug", values=metric)
        delta = (piv["mavacamten"] - piv["control"]).mean()
        control = piv["control"].mean()
        mava = piv["mavacamten"].mean()
        row[metric + "_delta"] = delta
        row[metric + "_control"] = control
        row[metric + "_mava"] = mava
        row[metric + "_pct"] = delta / control * 100
    donor_effects.append(row)
donor_effects = pd.DataFrame(donor_effects)
donor_effects.to_csv(OUT / "force_donor_effects.tsv", sep="\t", index=False)
print("\nDonor-level effects averaged over SL (n=6)")
for metric in metrics:
    delta = donor_effects[metric + "_delta"]
    pct = donor_effects[metric + "_pct"]
    try:
        p_wilcox = float(wilcoxon(donor_effects[metric + "_mava"], donor_effects[metric + "_control"]).pvalue)
    except Exception:
        p_wilcox = None
    p_t = float(ttest_rel(donor_effects[metric + "_mava"], donor_effects[metric + "_control"]).pvalue)
    n = len(delta)
    se = float(delta.std(ddof=1) / np.sqrt(n))
    tcrit = float(student_t.ppf(0.975, n - 1))
    pct_se = float(pct.std(ddof=1) / np.sqrt(n))
    summary["donor_level"][metric] = {
        "n": int(n), "n_delta_negative": int((delta < 0).sum()),
        "n_delta_positive": int((delta > 0).sum()),
        "delta_95ci_low": float(delta.mean() - tcrit * se),
        "delta_95ci_high": float(delta.mean() + tcrit * se),
        "percent_mean_95ci_low": float(pct.mean() - tcrit * pct_se),
        "percent_mean_95ci_high": float(pct.mean() + tcrit * pct_se),
        "control_mean": float(donor_effects[metric + "_control"].mean()),
        "mava_mean": float(donor_effects[metric + "_mava"].mean()),
        "mean_delta": float(delta.mean()), "median_delta": float(delta.median()),
        "mean_percent_delta": float(pct.mean()), "median_percent_delta": float(pct.median()),
        "wilcoxon_p": p_wilcox, "paired_t_p": p_t,
    }
    print(f"  {metric}: mean % delta={pct.mean():.2f}%, median %={pct.median():.2f}%, "
          f"delta={delta.mean():.4g}, Wilcoxon p={p_wilcox:.4g}, paired t p={p_t:.4g}, "
          f"donor %={np.round(pct.to_numpy(), 2).tolist()}")

primary_metrics = [metric for metric in metrics if metric != "hill_n_fit"]

def holm_adjust(p_key, out_key):
    ordered = sorted(primary_metrics, key=lambda metric: summary["donor_level"][metric][p_key])
    running = 0.0
    adjusted_values = {}
    for index, metric in enumerate(ordered):
        raw_p = summary["donor_level"][metric][p_key]
        adjusted = min(1.0, (len(primary_metrics) - index) * raw_p)
        running = max(running, adjusted)
        adjusted_values[metric] = running
    for metric in primary_metrics:
        summary["donor_level"][metric][out_key] = adjusted_values[metric]
    print(f"Holm-adjusted {p_key} values:",
          {k: round(v, 6) for k, v in adjusted_values.items()})

holm_adjust("paired_t_p", "paired_t_holm_p")
holm_adjust("wilcoxon_p", "wilcoxon_holm_p")

summary.update(summary_reconstruction)
(OUT / "force_summary.json").write_text(json.dumps(summary, indent=2))
