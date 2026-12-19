#!/usr/bin/env python3
"""Harmonize SBP GWAS and GTEx-v10 eQTL summary stats and run ABF colocalization.

The implementation follows the single-causal-variant-per-trait coloc model:
H0 no association, H1 trait 1 only, H2 trait 2 only, H3 distinct variants,
H4 one shared variant. Effect allele for eQTL is ALT; GWAS A1 is the effect allele.
"""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

TABLES = Path("analysis/tables")
EQTL_DIR = TABLES / "eqtl"
OUT = TABLES / "coloc"
OUT.mkdir(parents=True, exist_ok=True)

P1 = 1e-4
P2 = 1e-4
P12 = 1e-5
WINDOWS = {
    "lead_100kb": (2_225_253, 2_425_253),
    "lead_250kb": (2_075_253, 2_575_253),
    "cacna1c_tss_1mb": (970_690, 2_970_690),
}
TISSUE_N = {
    "Artery_Aorta": 472,
    "Artery_Tibial": 689,
    "Heart_Left_Ventricle": 449,
    "Whole_Blood": 800,
}

gwas = pd.read_csv(TABLES / "sbp_cacna1c_wide_liftover.tsv", sep="\t")
gwas = gwas[(gwas["pos38"] >= 900_000) & (gwas["pos38"] <= 3_100_000)].copy()
for col in ["a1", "a2"]:
    gwas[col] = gwas[col].str.upper()
gwas = gwas[(gwas["a1"].str.len() == 1) & (gwas["a2"].str.len() == 1)]
# Resolve any repeated ordered allele records by retaining the best-imputed/largest N row.
gwas = gwas.sort_values("n_effective", ascending=False).drop_duplicates(["pos38", "a1", "a2"], keep="first")
gwas_lookup = {(int(r.pos38), r.a1, r.a2): r for r in gwas.itertuples()}
print(f"GWAS SNP records: {len(gwas)}; unique position/allele keys: {len(gwas_lookup)}")


def logsumexp(values):
    values = np.asarray(values, dtype=float)
    maximum = np.max(values)
    return maximum + math.log(np.sum(np.exp(values - maximum)))


def estimate_sdy(se, maf, n):
    n = np.full(len(se), float(n)) if np.ndim(n) == 0 else np.asarray(n)
    keep = np.isfinite(se) & np.isfinite(maf) & (se > 0) & (maf > 0) & (maf < 0.5) & np.isfinite(n) & (n > 0)
    values = se[keep] * np.sqrt(2.0 * maf[keep] * (1.0 - maf[keep]) * np.asarray(n)[keep])
    return float(np.median(values))


def wakefield_lbf(beta, varbeta, w):
    z2 = beta * beta / varbeta
    ratio = w / (varbeta + w)
    return 0.5 * (np.log1p(-ratio) + ratio * z2)


def coloc_abf(beta1, se1, beta2, se2, sd1, sd2, prior_var):
    b1 = np.asarray(beta1) / sd1
    v1 = (np.asarray(se1) / sd1) ** 2
    b2 = np.asarray(beta2) / sd2
    v2 = (np.asarray(se2) / sd2) ** 2
    l1 = wakefield_lbf(b1, v1, prior_var)
    l2 = wakefield_lbf(b2, v2, prior_var)
    a = np.exp(l1 - l1.max())
    b = np.exp(l2 - l2.max())
    log_a_scale = float(l1.max())
    log_b_scale = float(l2.max())
    s1 = float(a.sum())
    s2 = float(b.sum())
    ab = a * b
    s12 = float(ab.sum())
    # Sum_{i != j} a_i b_j, evaluated without subtracting two huge products.
    h3_scaled = float(np.sum(a * np.maximum(s2 - b, 0.0)))
    hypotheses = np.array([
        0.0,
        math.log(P1) + log_a_scale + math.log(s1),
        math.log(P2) + log_b_scale + math.log(s2),
        math.log(P1) + math.log(P2) + log_a_scale + log_b_scale + math.log(max(h3_scaled, 1e-300)),
        math.log(P12) + log_a_scale + log_b_scale + math.log(max(s12, 1e-300)),
    ])
    norm = logsumexp(hypotheses)
    pp = np.exp(hypotheses - norm)
    snp_h4 = ab / s12 if s12 > 0 else np.zeros_like(ab)
    top_index = int(np.argmax(snp_h4))
    return {
        "PP_H0": pp[0], "PP_H1": pp[1], "PP_H2": pp[2],
        "PP_H3": pp[3], "PP_H4": pp[4],
        "top_h4_snp_index": top_index,
        "top_h4_snp_posterior": float(snp_h4[top_index]),
        "sum_lbf1": float(log_a_scale + math.log(s1)),
        "sum_lbf2": float(log_b_scale + math.log(s2)),
    }


def harmonize(eqtl):
    records = []
    flip_count = 0
    missing_count = 0
    eqtl = eqtl.drop_duplicates(["gene_id", "variant"], keep="first").copy()
    for row in eqtl.itertuples():
        pos = int(row.position)
        ref, alt = str(row.ref).upper(), str(row.alt).upper()
        if len(ref) != 1 or len(alt) != 1:
            continue
        g = gwas_lookup.get((pos, alt, ref))
        flip = False
        if g is None:
            g = gwas_lookup.get((pos, ref, alt))
            flip = True
        if g is None:
            missing_count += 1
            continue
        beta_g = float(g.beta_mmHg)
        if flip:
            beta_g = -beta_g
            flip_count += 1
        freq = float(g.freq_a1)
        maf_g = min(freq, 1.0 - freq)
        records.append({
            "position": pos,
            "variant": row.variant,
            "rsid": row.rsid if isinstance(row.rsid, str) else "",
            "gwas_beta": beta_g,
            "gwas_se": float(g.se),
            "gwas_p": float(g.p),
            "gwas_maf": maf_g,
            "gwas_n_eff": float(g.n_effective),
            "eqtl_beta": float(row.beta),
            "eqtl_se": float(row.se),
            "eqtl_p": float(row.pvalue),
            "eqtl_maf": float(row.maf),
            "median_tpm": float(row.median_tpm) if pd.notna(row.median_tpm) else np.nan,
        })
    return pd.DataFrame(records), flip_count, missing_count


gene_map = json.loads((TABLES / "locus_gene_symbols.json").read_text())
all_results = []
lead_tables = {}
for path in sorted(EQTL_DIR.glob("*.tsv")):
    tissue = path.name.split("_QTD")[0]
    qtd = path.name.split("_QTD")[1].split("_chr")[0]
    eqtl_all = pd.read_csv(path, sep="\t", low_memory=False)
    if eqtl_all.empty:
        print(f"{tissue}: no rows")
        continue
    print(f"\n{tissue} {qtd}: {len(eqtl_all)} rows, {eqtl_all.gene_id.nunique()} genes")
    for gene_id, eqtl_gene in eqtl_all.groupby("gene_id"):
        harmonized, flips, unmatched = harmonize(eqtl_gene)
        if harmonized.empty:
            continue
        symbol = (gene_map.get(gene_id) or {}).get("symbol") or gene_id
        for window_name, (start, end) in WINDOWS.items():
            d = harmonized[(harmonized.position >= start) & (harmonized.position <= end)].copy()
            if len(d) < 50:
                continue
            d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=[
                "gwas_beta", "gwas_se", "gwas_maf", "gwas_n_eff",
                "eqtl_beta", "eqtl_se", "eqtl_maf"])
            d = d[(d.gwas_se > 0) & (d.eqtl_se > 0) &
                  (d.gwas_maf > 0) & (d.eqtl_maf > 0)]
            if len(d) < 50:
                continue
            sd_g = estimate_sdy(d.gwas_se.to_numpy(), d.gwas_maf.to_numpy(), d.gwas_n_eff.to_numpy())
            sd_e = estimate_sdy(d.eqtl_se.to_numpy(), d.eqtl_maf.to_numpy(), TISSUE_N[tissue])
            if not np.isfinite(sd_g) or not np.isfinite(sd_e) or sd_g <= 0 or sd_e <= 0:
                continue
            prior_results = {}
            for w in [0.05, 0.15, 0.30]:
                prior_results[w] = coloc_abf(
                    d.gwas_beta.to_numpy(), d.gwas_se.to_numpy(),
                    d.eqtl_beta.to_numpy(), d.eqtl_se.to_numpy(),
                    sd_g, sd_e, w * w)
            default = prior_results[0.15]
            top_i = default["top_h4_snp_index"]
            top = d.iloc[top_i]
            gwas_lead = d.loc[d.gwas_p.idxmin()]
            eqtl_lead = d.loc[d.eqtl_p.idxmin()]
            result = {
                "tissue": tissue, "qtd": qtd, "gene_id": gene_id, "gene_symbol": symbol,
                "window": window_name, "start": start, "end": end,
                "n_snps": len(d), "allele_flips": flips,
                "gwas_min_p": float(d.gwas_p.min()),
                "gwas_lead_pos": int(gwas_lead.position),
                "gwas_lead_rsid": gwas_lead.rsid,
                "eqtl_min_p": float(d.eqtl_p.min()),
                "eqtl_lead_pos": int(eqtl_lead.position),
                "eqtl_lead_rsid": eqtl_lead.rsid,
                "eqtl_lead_beta_alt": float(eqtl_lead.eqtl_beta),
                "gwas_lead_beta_altaligned": float(gwas_lead.gwas_beta),
                "sdY_gwas_est": sd_g, "sdY_eqtl_est": sd_e,
                "top_h4_variant": top.variant, "top_h4_rsid": top.rsid,
                "top_h4_position": int(top.position),
                "top_h4_snp_posterior": default["top_h4_snp_posterior"],
                "top_h4_gwas_p": float(top.gwas_p), "top_h4_eqtl_p": float(top.eqtl_p),
                "PP_H0": default["PP_H0"], "PP_H1": default["PP_H1"],
                "PP_H2": default["PP_H2"], "PP_H3": default["PP_H3"],
                "PP_H4": default["PP_H4"],
                "PP_H4_W005": prior_results[0.05]["PP_H4"],
                "PP_H4_W030": prior_results[0.30]["PP_H4"],
            }
            all_results.append(result)
            if gene_id == "ENSG00000151067" and window_name == "lead_250kb":
                d.to_csv(OUT / f"shared_{tissue}_CACNA1C_lead_250kb.tsv", sep="\t", index=False)

results = pd.DataFrame(all_results)
results.to_csv(OUT / "coloc_all_results.tsv", sep="\t", index=False)
print(f"\nWrote {len(results)} gene/window/tissue colocalization results")
for window in WINDOWS:
    print(f"\n=== Top H4 results, {window} ===")
    view = results[(results.window == window) & (results.n_snps >= 100)]
    cols = ["tissue", "gene_symbol", "n_snps", "gwas_min_p", "eqtl_min_p",
            "PP_H3", "PP_H4", "PP_H4_W005", "PP_H4_W030", "top_h4_variant",
            "top_h4_snp_posterior"]
    print(view.sort_values("PP_H4", ascending=False)[cols].head(25).to_string(index=False))
print("\n=== CACNA1C all ===")
cols = ["tissue", "window", "n_snps", "gwas_min_p", "eqtl_min_p", "sdY_gwas_est",
        "sdY_eqtl_est", "PP_H0", "PP_H1", "PP_H2", "PP_H3", "PP_H4",
        "PP_H4_W005", "PP_H4_W030", "top_h4_variant", "top_h4_snp_posterior"]
print(results[results.gene_id == "ENSG00000151067"][cols].to_string(index=False))
