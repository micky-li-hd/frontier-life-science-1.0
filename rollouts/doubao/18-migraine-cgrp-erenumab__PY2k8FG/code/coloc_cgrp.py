import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp

ROOT = Path("/app")
EQTL_DIR = ROOT / "data/raw/eqtl"
GWAS_DIR = ROOT / "data/raw/gwas/regions"
OUT = ROOT / "analysis/tables"
GENES = {
    "CALCA": "ENSG00000110680",
    "CALCB": "ENSG00000175868",
    "CALCRL": "ENSG00000064989",
    "RAMP1": "ENSG00000132329",
}
TISSUES = {
    "QTD000141": "artery_tibial",
    "QTD000186": "brain_hypothalamus",
    "QTD000201": "brain_spinal_cord",
    "QTD000286": "tibial_nerve",
}
COORDS = json.loads((GWAS_DIR / "manifest.json").read_text())["gene_coordinates"]


def variant_key(chrom, pos, allele_a, allele_b):
    return f"{chrom}:{int(pos)}:" + ":".join(sorted([str(allele_a), str(allele_b)]))


def gwas_frame(gene):
    rows = []
    path = GWAS_DIR / f"GCST90468142_{gene}_plus1Mb.tsv"
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        try:
            beta = float(fields[4])
            se = float(fields[5])
            pvalue = float(fields[7])
            maf = min(float(fields[6]), 1 - float(fields[6]))
        except (ValueError, IndexError):
            continue
        if not all(math.isfinite(x) for x in [beta, se, pvalue, maf]) or se <= 0 or maf <= 0:
            continue
        rows.append({
            "snp": variant_key(fields[0], fields[1], fields[2], fields[3]),
            "position": int(fields[1]),
            "beta": beta,
            "varbeta": se * se,
            "pvalue": pvalue,
            "MAF": maf,
            "rsid": next((x for x in fields[9:] if x.startswith("rs")), fields[8]),
        })
    return pd.DataFrame(rows).drop_duplicates("snp")


def eqtl_frame(dataset, gene_id):
    path = EQTL_DIR / f"{dataset}_cgrp_rows.tsv"
    frame = pd.read_csv(path, sep="\t", low_memory=False)
    frame = frame[frame.gene_id == gene_id].copy()
    rows = []
    for _, row in frame.iterrows():
        try:
            beta = float(row.beta)
            se = float(row.se)
            pvalue = float(row.pvalue)
            maf = min(float(row.maf), 1 - float(row.maf))
        except (ValueError, TypeError):
            continue
        if not all(math.isfinite(x) for x in [beta, se, pvalue, maf]) or se <= 0 or maf <= 0:
            continue
        rows.append({
            "snp": variant_key(row.chromosome, row.position, row.ref, row.alt),
            "position": int(row.position),
            "beta": beta,
            "varbeta": se * se,
            "pvalue": pvalue,
            "MAF": maf,
            "rsid": row.rsid,
        })
    return pd.DataFrame(rows).drop_duplicates("snp")


def log_abf(frame, prior_sd, suffix):
    variance = frame[f"varbeta_{suffix}"].to_numpy()
    z = frame[f"beta_{suffix}"].to_numpy() / np.sqrt(variance)
    prior_variance = prior_sd * prior_sd
    r = prior_variance / (prior_variance + variance)
    return 0.5 * (np.log(1 - r) + r * z * z)


def logdiff(a, b):
    if b >= a:
        return -np.inf
    return a + math.log1p(-math.exp(b - a))


def coloc(gwas, eqtl, p1=1e-4, p2=1e-4, p12=1e-5):
    merged = gwas.merge(eqtl, on="snp", suffixes=("_gwas", "_eqtl"))
    if merged.empty:
        return None
    l1 = log_abf(merged, 0.2, "gwas")
    l2 = log_abf(merged, 0.15, "eqtl")
    lsum = l1 + l2
    log_s1 = logsumexp(l1)
    log_s2 = logsumexp(l2)
    log_same = logsumexp(lsum)
    hypotheses = np.array([
        0.0,
        math.log(p1) + log_s1,
        math.log(p2) + log_s2,
        math.log(p1) + math.log(p2) + logdiff(log_s1 + log_s2, log_same),
        math.log(p12) + log_same,
    ])
    posterior = np.exp(hypotheses - logsumexp(hypotheses))
    snp_pp_h4 = np.exp(lsum - log_same)
    best_index = int(np.argmax(snp_pp_h4))
    return {
        "n_snps": len(merged),
        "PP_H0": posterior[0],
        "PP_H1": posterior[1],
        "PP_H2": posterior[2],
        "PP_H3": posterior[3],
        "PP_H4": posterior[4],
        "top_h4_snp": merged.iloc[best_index].rsid_gwas,
        "top_h4_snp_position": int(merged.iloc[best_index].position_gwas),
        "top_h4_snp_pp": snp_pp_h4[best_index],
        "top_h4_gwas_p": float(merged.iloc[best_index].pvalue_gwas),
        "top_h4_eqtl_p": float(merged.iloc[best_index].pvalue_eqtl),
        "min_gwas_p": float(merged.pvalue_gwas.min()),
        "min_eqtl_p": float(merged.pvalue_eqtl.min()),
    }


def main():
    summaries = []
    for gene, gene_id in GENES.items():
        gwas_all = gwas_frame(gene)
        locus = COORDS[gene]
        for flank in [100_000, 500_000]:
            gwas = gwas_all[
                (gwas_all.position >= locus["start"] - flank)
                & (gwas_all.position <= locus["end"] + flank)
            ]
            for dataset, tissue in TISSUES.items():
                eqtl_all = eqtl_frame(dataset, gene_id)
                if eqtl_all.empty:
                    continue
                eqtl = eqtl_all[
                    (eqtl_all.position >= locus["start"] - flank)
                    & (eqtl_all.position <= locus["end"] + flank)
                ]
                result = coloc(gwas, eqtl)
                if result is None:
                    continue
                row = {"gene": gene, "flank_bp": flank, "eqtl_dataset": dataset, "tissue": tissue, **result}
                summaries.append(row)
                print(
                    f"{gene:6s} {flank//1000:3d}kb {tissue:18s} n={result['n_snps']:4d} "
                    f"H3={result['PP_H3']:.3g} H4={result['PP_H4']:.3g} "
                    f"top={result['top_h4_snp']} GWASp={result['top_h4_gwas_p']:.3g} "
                    f"eQTLp={result['top_h4_eqtl_p']:.3g}",
                    flush=True,
                )
    frame = pd.DataFrame(summaries)
    frame.to_csv(OUT / "coloc_cgrp_summary.csv", index=False)
    (OUT / "coloc_cgrp_summary.json").write_text(json.dumps(summaries, indent=2) + "\n")


if __name__ == "__main__":
    main()
