#!/usr/bin/env python3
"""Rebuild TCGA-SKCM MAPK driver-case classifications from open GDC MAFs."""

import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "gdc_skcm"
OUT = ROOT / "analysis" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

DRIVER_GENES = {"BRAF", "NRAS", "NF1", "KRAS", "HRAS"}
NONSILENT = {
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "In_Frame_Del",
    "In_Frame_Ins",
    "Splice_Site",
    "Translation_Start_Site",
    "Nonstop_Mutation",
}
TRUNCATING = {
    "Nonsense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "Splice_Site",
    "Translation_Start_Site",
    "Nonstop_Mutation",
}
USECOLS = [
    "Hugo_Symbol",
    "Variant_Classification",
    "Variant_Type",
    "HGVSp_Short",
    "all_effects",
    "Tumor_Sample_Barcode",
    "case_id",
    "t_depth",
    "t_ref_count",
    "t_alt_count",
    "RNA_Support",
    "RNA_depth",
    "RNA_ref_count",
    "RNA_alt_count",
    "callers",
]
BRAF_MANE_TRANSCRIPT = "ENST00000646891"


def barcode_sample_type(barcode: str) -> str:
    parts = str(barcode).split("-")
    if len(parts) < 4:
        return "unknown"
    code = parts[3][:2]
    return {
        "01": "primary solid tumor",
        "02": "recurrent solid tumor",
        "06": "metastatic",
        "07": "additional metastasis",
    }.get(code, f"TCGA sample code {code}")


def braf_mane_protein_change(all_effects: object) -> str:
    """Extract the protein consequence on UniProt/MANE transcript ENST00000646891."""
    for effect in str(all_effects).split(";"):
        fields = effect.split(",")
        if len(fields) >= 4 and fields[0] == "BRAF" and fields[3].startswith(BRAF_MANE_TRANSCRIPT):
            return fields[2]
    return ""


def has_braf_v600e(all_effects: object) -> bool:
    for effect in str(all_effects).split(";"):
        fields = effect.split(",")
        if len(fields) >= 4 and fields[0] == "BRAF" and fields[2] == "p.V600E":
            return True
    return False


def main() -> None:
    files_payload = json.loads((RAW / "maf_files.json").read_text())
    hits = files_payload["data"]["hits"]
    rows = []
    braf_rows = []
    file_summaries = []
    for index, hit in enumerate(hits, 1):
        path = RAW / "maf" / hit["file_name"]
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            maf = pd.read_csv(handle, sep="\t", comment="#", low_memory=False)
        missing = [c for c in USECOLS if c not in maf.columns]
        if missing:
            raise RuntimeError(f"{path.name} missing columns: {missing}")
        maf = maf[USECOLS].copy()
        maf["BRAF_MANE_HGVSp"] = maf["all_effects"].map(braf_mane_protein_change)
        maf["BRAF_V600E_any_transcript"] = maf["all_effects"].map(has_braf_v600e)
        maf["case_submitter_id"] = hit["cases"][0]["submitter_id"]
        maf["file_id"] = hit["file_id"]
        nonsilent = maf["Variant_Classification"].isin(NONSILENT)
        selected = maf[nonsilent & maf["Hugo_Symbol"].isin(DRIVER_GENES)].copy()
        rows.append(selected)
        braf = maf[maf["Hugo_Symbol"].eq("BRAF")].copy()
        braf_rows.append(braf)
        file_summaries.append(
            {
                "file_id": hit["file_id"],
                "case_submitter_id": hit["cases"][0]["submitter_id"],
                "tumor_barcode": str(maf["Tumor_Sample_Barcode"].iloc[0]) if len(maf) else "",
                "sample_type": barcode_sample_type(maf["Tumor_Sample_Barcode"].iloc[0]) if len(maf) else "empty",
                "n_mutation_rows": int(len(maf)),
                "n_nonsilent": int(nonsilent.sum()),
                "n_selected_nonsilent": int(len(selected)),
            }
        )
        if index % 50 == 0 or index == len(hits):
            print(f"parsed {index}/{len(hits)}", flush=True)

    selected = pd.concat(rows, ignore_index=True)
    braf_all = pd.concat(braf_rows, ignore_index=True)
    selected.to_csv(OUT / "tcga_selected_MAPK_mutations.tsv", sep="\t", index=False)
    braf_all.to_csv(OUT / "tcga_all_BRAF_mutation_rows.tsv", sep="\t", index=False)
    files = pd.DataFrame(file_summaries)
    files.to_csv(OUT / "tcga_maf_file_summary.tsv", sep="\t", index=False)

    cases = sorted(files["case_submitter_id"].unique())
    genotypes = pd.DataFrame({"case_submitter_id": cases})

    def case_set(mask) -> set:
        return set(selected.loc[mask, "case_submitter_id"])

    braf_v600e = case_set(selected["Hugo_Symbol"].eq("BRAF") & selected["BRAF_V600E_any_transcript"])
    braf_other = case_set(selected["Hugo_Symbol"].eq("BRAF")) - braf_v600e
    nras_hot = case_set(
        selected["Hugo_Symbol"].eq("NRAS")
        & selected["HGVSp_Short"].str.match(r"p\.(G12|G13|Q61)", na=False)
    )
    kras_hot = case_set(
        selected["Hugo_Symbol"].eq("KRAS")
        & selected["HGVSp_Short"].str.match(r"p\.(G12|G13|Q61)", na=False)
    )
    hras_hot = case_set(
        selected["Hugo_Symbol"].eq("HRAS")
        & selected["HGVSp_Short"].str.match(r"p\.(G12|G13|Q61)", na=False)
    )
    nf1_lof = case_set(selected["Hugo_Symbol"].eq("NF1") & selected["Variant_Classification"].isin(TRUNCATING))
    nf1_any = case_set(selected["Hugo_Symbol"].eq("NF1"))

    genotypes["BRAF_V600E"] = genotypes["case_submitter_id"].isin(braf_v600e)
    genotypes["BRAF_other_only"] = genotypes["case_submitter_id"].isin(braf_other) & ~genotypes["BRAF_V600E"]
    genotypes["NRAS_hotspot"] = genotypes["case_submitter_id"].isin(nras_hot)
    genotypes["KRAS_hotspot"] = genotypes["case_submitter_id"].isin(kras_hot)
    genotypes["HRAS_hotspot"] = genotypes["case_submitter_id"].isin(hras_hot)
    genotypes["NF1_LoF"] = genotypes["case_submitter_id"].isin(nf1_lof)
    genotypes["NF1_any_nonsilent"] = genotypes["case_submitter_id"].isin(nf1_any)
    genotypes["sample_type"] = genotypes["case_submitter_id"].map(
        files.groupby("case_submitter_id")["sample_type"].agg(lambda x: ";".join(sorted(set(x))))
    )
    genotypes.to_csv(OUT / "tcga_case_MAPK_genotypes.tsv", sep="\t", index=False)

    def fisher_exposure(a: set, b: set) -> dict:
        a, b = set(a), set(b)
        table = [
            [len(a & b), len(a - b)],
            [len(b - a), len(set(cases) - a - b)],
        ]
        odds, pvalue = stats.fisher_exact(table, alternative="two-sided")
        return {
            "table_rows": ["in_A", "not_A"],
            "table_columns": ["in_B", "not_B"],
            "table": table,
            "odds_ratio": float(odds),
            "fisher_p": float(pvalue),
        }

    v600e_variants = selected.loc[
        selected["Hugo_Symbol"].eq("BRAF") & selected["BRAF_V600E_any_transcript"]
    ].copy()
    v600e_variants["tumor_vaf"] = pd.to_numeric(v600e_variants["t_alt_count"], errors="coerce") / pd.to_numeric(
        v600e_variants["t_depth"], errors="coerce"
    )
    rna_alt = pd.to_numeric(v600e_variants["RNA_alt_count"], errors="coerce")
    rna_depth = pd.to_numeric(v600e_variants["RNA_depth"], errors="coerce")

    codon_counts = []
    for value in selected.loc[selected["Hugo_Symbol"].eq("BRAF"), "BRAF_MANE_HGVSp"].dropna():
        match = re.match(r"p\.([A-Za-z*]+)(\d+)", value)
        if match:
            codon_counts.append(int(match.group(2)))
    codon_series = pd.Series(codon_counts, name="codon")

    result = {
        "data_release": "GDC Data Release queried during analysis; open TCGA-SKCM Masked Somatic Mutation files",
        "files": int(len(hits)),
        "cases": int(len(cases)),
        "sample_types": files["sample_type"].value_counts().to_dict(),
        "case_counts": {
            "BRAF_V600E": int(len(braf_v600e)),
            "BRAF_other_any": int(len(braf_other)),
            "NRAS_hotspot": int(len(nras_hot)),
            "KRAS_hotspot": int(len(kras_hot)),
            "HRAS_hotspot": int(len(hras_hot)),
            "NF1_truncating": int(len(nf1_lof)),
            "NF1_any_nonsilent": int(len(nf1_any)),
        },
        "case_fractions": {
            "BRAF_V600E": float(len(braf_v600e) / len(cases)),
            "NRAS_hotspot": float(len(nras_hot) / len(cases)),
            "NF1_truncating": float(len(nf1_lof) / len(cases)),
        },
        "BRAF_nonsilent_variant_rows_at_codon600": int((codon_series == 600).sum()),
        "BRAF_nonsilent_variant_rows_with_codon_annotation": int(len(codon_series)),
        "BRAF_codon_counts_top20": codon_series.value_counts().head(20).astype(int).to_dict(),
        "exclusivity": {
            "BRAF_V600E_vs_NRAS_hotspot": fisher_exposure(braf_v600e, nras_hot),
            "BRAF_V600E_vs_NF1_truncating": fisher_exposure(braf_v600e, nf1_lof),
            "BRAF_V600E_vs_any_RAS_hotspot": fisher_exposure(braf_v600e, nras_hot | kras_hot | hras_hot),
        },
        "V600E_VAF": {
            "n_nonmissing": int(v600e_variants["tumor_vaf"].notna().sum()),
            "median": float(v600e_variants["tumor_vaf"].median()),
            "q25": float(v600e_variants["tumor_vaf"].quantile(0.25)),
            "q75": float(v600e_variants["tumor_vaf"].quantile(0.75)),
        },
        "V600E_RNA_support": {
            "n_rows": int(len(v600e_variants)),
            "n_RNA_Support_yes": int(v600e_variants["RNA_Support"].astype(str).str.lower().eq("yes").sum()),
            "n_with_RNA_alt_count_gt0": int((rna_alt > 0).sum()),
            "n_with_RNA_depth_gt0": int((rna_depth > 0).sum()),
            "median_RNA_alt_count_when_depth_gt0": float(rna_alt[rna_depth > 0].median()),
        },
    }
    with (OUT / "tcga_results.json").open("w") as handle:
        json.dump(result, handle, indent=2)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
