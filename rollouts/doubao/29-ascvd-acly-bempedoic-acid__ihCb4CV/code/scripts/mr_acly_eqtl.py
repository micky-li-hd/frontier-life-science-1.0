#!/usr/bin/env python3
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm


ROOT = Path("/app")
OUT = ROOT / "analysis" / "tables"
LOG = ROOT / "analysis" / "logs" / "mr_acly_eqtl.log"
EQTL_DIR = ROOT / "data/raw/gtex/dynamic"
INDEPENDENT = ROOT / "data/raw/gtex/acly_independentEqtl_all.json"
GWAS = {
    "LDL": ROOT / "data/raw/gwas/GCST90018961_chr17_39.5_42.5Mb.tsv",
    "CAD": ROOT / "data/raw/gwas/GCST90132314_chr17_39.5_42.5Mb.tsv",
}


def bh_adjust(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    adjusted = ranked * len(pvalues) / np.arange(1, len(pvalues) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    result = np.empty_like(adjusted)
    result[order] = adjusted
    return result


def load_exposure():
    rows = json.loads(INDEPENDENT.read_text())["data"]
    records = []
    for row in rows:
        variant = row["variantId"]
        _, pos, ref, alt, build = variant.split("_")
        path = EQTL_DIR / f"{row['tissueSiteDetailId']}__{variant}.json"
        dynamic = json.loads(path.read_text())
        assert dynamic["variantId"] == variant
        records.append({
            "tissue": row["tissueSiteDetailId"],
            "variant_id": variant,
            "rsid": row["snpId"],
            "pos": int(pos),
            "gtex_ref": ref,
            "gtex_alt": alt,
            "independent_nes": row["nes"],
            "independent_p": row["pValue"],
            "exposure_beta": dynamic["nes"],
            "exposure_se": dynamic["error"],
            "exposure_t": dynamic["tStatistic"],
            "exposure_p": dynamic["pValue"],
            "exposure_maf": dynamic["maf"],
            "n_samples": len(dynamic["data"]),
            "n_ref_ref": dynamic["homoRefCount"],
            "n_het": dynamic["hetCount"],
            "n_alt_alt": dynamic["homoAltCount"],
            "F": (dynamic["nes"] / dynamic["error"]) ** 2,
        })
    return pd.DataFrame(records)


def align_and_ratio(exposure, gwas_path, trait):
    gwas = pd.read_csv(gwas_path, sep="\t", low_memory=False)
    for col in ["base_pair_location", "beta", "standard_error", "p_value", "effect_allele_frequency"]:
        gwas[col] = pd.to_numeric(gwas[col], errors="coerce")
    records = []
    unmatched = []
    for _, inst in exposure.iterrows():
        matches = gwas[gwas.rsid == inst.rsid]
        matches = matches[matches.base_pair_location == inst.pos]
        chosen = None
        alignment = None
        for _, hit in matches.iterrows():
            ea, oa = str(hit.effect_allele), str(hit.other_allele)
            if ea == inst.gtex_alt and oa == inst.gtex_ref:
                chosen, alignment = hit, 1
                break
            if ea == inst.gtex_ref and oa == inst.gtex_alt:
                chosen, alignment = hit, -1
                break
        if chosen is None:
            unmatched.append({
                "trait": trait, "tissue": inst.tissue, "rsid": inst.rsid,
                "reason": "no position/allele-compatible GWAS row",
                "n_position_matches": int(len(matches)),
            })
            continue
        exposure_beta = float(inst.exposure_beta)
        outcome_beta = float(chosen.beta) * alignment
        outcome_se_reported = float(chosen.standard_error)
        outcome_p = float(chosen.p_value)
        outcome_z_from_p = math.copysign(norm.isf(outcome_p / 2), outcome_beta) if outcome_p > 0 else np.nan
        outcome_se_p_derived = abs(outcome_beta / outcome_z_from_p) if np.isfinite(outcome_z_from_p) and outcome_z_from_p else np.nan
        ratio = outcome_beta / exposure_beta
        outcome_se = outcome_se_p_derived
        ratio_se = math.sqrt(
            (outcome_se / exposure_beta) ** 2
            + (outcome_beta * float(inst.exposure_se) / exposure_beta ** 2) ** 2
        )
        z = ratio / ratio_se
        record = inst.to_dict()
        record.update({
            "trait": trait,
            "gwas_effect_allele": str(chosen.effect_allele),
            "gwas_other_allele": str(chosen.other_allele),
            "alignment_to_gtex_alt": alignment,
            "gwas_eaf": float(chosen.effect_allele_frequency),
            "outcome_beta": outcome_beta,
            "outcome_se_reported": outcome_se_reported,
            "outcome_se_p_derived": outcome_se_p_derived,
            "outcome_z_from_p": outcome_z_from_p,
            "outcome_p": outcome_p,
            "ratio_beta": ratio,
            "ratio_se_delta": ratio_se,
            "ratio_ci_low": ratio - norm.ppf(0.975) * ratio_se,
            "ratio_ci_high": ratio + norm.ppf(0.975) * ratio_se,
            "ratio_p": 2 * norm.sf(abs(z)),
        })
        records.append(record)
    result = pd.DataFrame(records)
    if len(result):
        result["ratio_BH_q_within_trait"] = bh_adjust(result.ratio_p)
        result["ratio_bonferroni_p"] = np.minimum(result.ratio_p * len(result), 1.0)
        result["strong_F_ge_10"] = result.F >= 10
    return result, unmatched


def main():
    exposure = load_exposure()
    exposure.to_csv(OUT / "acly_eqtl_instruments.tsv", sep="\t", index=False)
    all_results = []
    all_unmatched = []
    lines = [f"Loaded {len(exposure)} conditionally independent GTEx ACLY eQTL records."]
    for trait, path in GWAS.items():
        result, unmatched = align_and_ratio(exposure, path, trait)
        result = result.sort_values(["ratio_p", "tissue"])
        result.to_csv(OUT / f"mr_acly_eqtl_{trait.lower()}.tsv", sep="\t", index=False)
        all_results.append(result)
        all_unmatched.extend(unmatched)
        lines.append(f"\n[{trait}] matched {len(result)} of {len(exposure)} instruments; unmatched {len(unmatched)}")
        lines.append(f"effect-allele flips: {int((result.alignment_to_gtex_alt == -1).sum()) if len(result) else 0}")
        lines.append(f"F >= 10: {int(result.strong_F_ge_10.sum()) if len(result) else 0}/{len(result)}")
        if len(result):
            lines.append(f"ratio direction positive: {int((result.ratio_beta > 0).sum())}/{len(result)}")
            lines.append(f"nominal ratio p<0.05: {int((result.ratio_p < 0.05).sum())}; BH q<0.05: {int((result.ratio_BH_q_within_trait < 0.05).sum())}; Bonferroni p<0.05: {int((result.ratio_bonferroni_p < 0.05).sum())}")
            cols = ["tissue", "rsid", "pos", "exposure_beta", "exposure_se", "F", "outcome_beta", "outcome_p", "ratio_beta", "ratio_se_delta", "ratio_p", "ratio_BH_q_within_trait", "ratio_bonferroni_p"]
            lines.append(result[cols].to_string(index=False, float_format=lambda x: f"{x:.6g}"))
        if unmatched:
            lines.append("Unmatched: " + json.dumps(unmatched))
    combined = pd.concat(all_results, ignore_index=True)
    combined.to_csv(OUT / "mr_acly_eqtl_all.tsv", sep="\t", index=False)
    (OUT / "mr_unmatched.json").write_text(json.dumps(all_unmatched, indent=2) + "\n")
    lines.extend([
        "",
        "Interpretation constraints: one-instrument Wald ratios per tissue; no cross-tissue meta-analysis.",
        "Tissues and variants share donors/linkage disequilibrium, so rows are not independent tests.",
        "Ratio SE uses the delta method with both eQTL and GWAS uncertainty; GWAS SE is p-derived because displayed beta/SE are rounded.",
        "Ratio scale is GWAS beta per one GTEx normalized-expression NES unit, not a clinical LDL unit.",
        "No liver independent eQTL was present in the supplied GTEx records.",
    ])
    LOG.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
