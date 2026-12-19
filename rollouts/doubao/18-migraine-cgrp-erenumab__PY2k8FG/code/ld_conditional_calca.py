import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
from scipy.stats import norm

ROOT = Path("/app")
REGION = ROOT / "data/raw/gwas/regions"
REF = ROOT / "data/raw/reference"
OUT = ROOT / "analysis/tables"

PANEL = pd.read_csv(REF / "1000g_samples.panel", sep="\t", dtype=str)
EUR = [x for x in PANEL.loc[PANEL.super_pop == "EUR", "sample"] if x]
URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr11.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
INDEX = str(REF / "1000g_chr11.vcf.gz.tbi")


def original_position(variant_id):
    match = re.match(r"^11_(\d+)_([ACGT]+)_([ACGT]+)$", variant_id)
    return (int(match.group(1)), match.group(2), match.group(3)) if match else (None, None, None)


def main():
    rows = []
    for line in (REGION / "GCST90468142_CALCA_plus1Mb.tsv").read_text().splitlines():
        fields = line.split("\t")
        pos = int(fields[1])
        if not (14966622 - 100000 <= pos <= 14972357 + 100000):
            continue
        b37_pos, original_a, original_b = original_position(fields[8])
        rows.append({
            "rsid": next((x for x in fields[9:] if x.startswith("rs")), fields[8]),
            "pos38": pos,
            "effect": fields[2],
            "other": fields[3],
            "beta": float(fields[4]),
            "se": float(fields[5]),
            "p": float(fields[7]),
            "b37_pos": b37_pos,
            "variant_id": fields[8],
        })
    gwas = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
    selected = gwas.head(30).copy()
    wanted = set(selected.b37_pos.dropna().astype(int))

    vcf = pysam.VariantFile(URL, index_filename=INDEX)
    available = set(vcf.header.samples)
    samples = [sample for sample in EUR if sample in available]
    dosages = {}
    record_alleles = {}
    start = int(min(wanted)) - 100
    end = int(max(wanted)) + 100
    for record in vcf.fetch("11", start - 1, end):
        if record.pos not in wanted or len(record.alts or ()) != 1:
            continue
        alleles = {record.ref, record.alts[0]}
        for _, row in selected[selected.b37_pos == record.pos].iterrows():
            if {row.effect, row.other} != alleles:
                continue
            vector = []
            for sample in samples:
                genotype = record.samples[sample]["GT"]
                if genotype is None or None in genotype:
                    vector.append(np.nan)
                else:
                    vector.append(sum(allele is not None and allele > 0 for allele in genotype))
            key = row.rsid
            array = np.array(vector, dtype=float)
            if np.isfinite(array).sum() > 100 and np.nanstd(array) > 0:
                if row.effect == record.ref:
                    array = 2 - array
                dosages[key] = array
                record_alleles[key] = {"ref": record.ref, "alt": record.alts[0], "effect_aligned_to_alt": row.effect == record.alts[0]}

    lead = gwas.iloc[0].rsid
    if lead not in dosages:
        lead = next((rsid for rsid in gwas.rsid if rsid in dosages), None)
    if lead is None:
        raise RuntimeError("No lead genotype matched")
    lead_dosage = dosages[lead]
    ld_rows = []
    for _, row in gwas.head(50).iterrows():
        rsid = row.rsid
        if rsid not in dosages:
            continue
        dosage = dosages[rsid]
        valid = np.isfinite(dosage) & np.isfinite(lead_dosage)
        r = float(np.corrcoef(dosage[valid], lead_dosage[valid])[0, 1])
        z = row.beta / row.se
        denominator = math.sqrt(max(1e-12, 1 - r * r))
        conditional_z = (z - r * (gwas.loc[gwas.rsid == lead, "beta"].iloc[0] / gwas.loc[gwas.rsid == lead, "se"].iloc[0])) / denominator
        ld_rows.append({
            "rsid": rsid,
            "pos38": row.pos38,
            "p_marginal": row.p,
            "beta": row.beta,
            "se": row.se,
            "r_with_lead": r,
            "r2_with_lead": r * r,
            "z_marginal": z,
            "z_conditional_on_lead": conditional_z,
            "p_conditional_on_lead_approx": 2 * norm.sf(abs(conditional_z)),
            "lead": lead,
        })
    result = pd.DataFrame(ld_rows)
    result.to_csv(OUT / "calca_ld_conditional.csv", index=False)
    metadata = {
        "reference": "1000 Genomes phase 3, EUR samples",
        "n_eur": len(samples),
        "lead": lead,
        "lead_record": record_alleles.get(lead),
        "n_top50_matched": len(result),
        "method": "Pearson dosage correlation; two-SNP approximate conditional z=(z_j-r*z_lead)/sqrt(1-r^2)",
    }
    (OUT / "calca_ld_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))
    print(result.head(20).to_string(index=False))


if __name__ == "__main__":
    main()
