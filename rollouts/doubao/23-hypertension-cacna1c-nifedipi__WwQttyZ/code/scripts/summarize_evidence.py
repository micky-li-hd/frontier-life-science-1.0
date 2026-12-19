#!/usr/bin/env python3
"""Recompute and consolidate the exact values used in proof/report.md."""
import gzip
import json
import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import pyliftover
from rdkit import Chem

ROOT = Path(".")
TABLES = ROOT / "analysis/tables"
PROOF = TABLES / "proof"
PROOF.mkdir(parents=True, exist_ok=True)


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if pd.isna(value):
        return None
    return value


summary = {}

scan = json.loads((TABLES / "sbp_gwas_scan_summary.json").read_text())
wide = pd.read_csv(TABLES / "sbp_cacna1c_wide_hg19.tsv", sep="\t")
lifted = pd.read_csv(TABLES / "sbp_cacna1c_wide_liftover.tsv", sep="\t")
lead = wide.loc[wide.p.idxmin()]
lead38 = lifted.loc[lifted.marker == lead.marker].iloc[0]
significant = pd.read_csv(TABLES / "sbp_genomewide_significant.tsv", sep="\t")
significant["mb_bin"] = (significant.pos // 1_000_000).astype(int)
bin_min_p = significant.groupby(["chr", "mb_bin"]).p.min().sort_values()
target_bin = (int(lead.chr), int(lead.pos // 1_000_000))
rank = int(list(bin_min_p.index).index(target_bin) + 1)

lo = pyliftover.LiftOver("data/raw/hg19ToHg38.over.chain.gz", use_web=False)
match_count = 0
conversion_strands = set()
for row in lifted.itertuples():
    result = lo.convert_coordinate(f"chr{row.chr}", int(row.pos) - 1, "+")
    if len(result) != 1:
        continue
    chrom, pos0, strand, _ = result[0]
    conversion_strands.add(strand)
    if chrom == f"chr{row.chr}" and pos0 + 1 == int(row.pos38):
        match_count += 1

eqtl_counts = {}
for tissue, qtd in [("Artery_Aorta", "QTD000131"), ("Artery_Tibial", "QTD000141"),
                    ("Heart_Left_Ventricle", "QTD000256"), ("Whole_Blood", "QTD000356")]:
    eqtl_path = TABLES / f"eqtl/{tissue}_{qtd}_chr12_900000_3100000.tsv"
    eqtl_df = pd.read_csv(eqtl_path, sep="\t", low_memory=False)
    cac_df = eqtl_df[eqtl_df.gene_id == "ENSG00000151067"]
    eqtl_counts[tissue] = {"all_region_rows": len(eqtl_df), "cacna1c_rows": len(cac_df),
                           "cacna1c_min_p": float(cac_df.pvalue.min()) if len(cac_df) else None}
summary["eqtl_extract_counts"] = eqtl_counts

coloc = pd.read_csv(TABLES / "coloc/coloc_all_results.tsv", sep="\t")
cac = coloc[coloc.gene_id == "ENSG00000151067"].copy()
sd_g = float(cac[(cac.tissue == "Artery_Aorta") & (cac.window == "lead_100kb")].sdY_gwas_est.iloc[0])
f = float(lead.freq_a1)
beta = float(lead.beta_mmHg)
var_add = 2 * f * (1 - f) * beta ** 2
var_pct = 100 * var_add / sd_g ** 2

summary["gwas"] = {
    "source": "GCST006624 Evangelou SBP summary statistics",
    "source_url": "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006624/Evangelou_30224653_SBP.txt.gz",
    "build": "hg19/GRCh37",
    "effect_allele": "Allele1",
    "effect_unit": "mmHg per Allele1",
    "rows_parsed": scan["rows_parsed"],
    "p_lt_5e8_variant_rows": scan["p_threshold_counts"]["5e-08"],
    "one_mb_bins_with_at_least_one_p_lt_5e8": scan["genome_wide_significant_1mb_bins"],
    "wide_extract": {"hg19_start": 1_000_000, "hg19_end": 3_200_000, "rows": len(wide),
                     "p_lt_5e8": int((wide.p < 5e-8).sum()),
                     "p_lt_1e6": int((wide.p < 1e-6).sum())},
    "lead_hg19": lead.to_dict(),
    "lead_hg38_position": int(lead38.pos38),
    "lead_rsid_from_hg38_eqtl_table": cac[(cac.tissue == "Artery_Aorta") & (cac.window == "lead_100kb")].gwas_lead_rsid.iloc[0],
    "lead_1mb_bin": {"chr": target_bin[0], "start_mb": target_bin[1], "rank_by_min_p_among_significant_bins": rank,
                     "rank_denominator": len(bin_min_p), "bin_min_p": float(bin_min_p.loc[target_bin])},
    "sdY_gwas_median_se_N_estimate_mmHg": sd_g,
    "lead_variant_additive_variance_mmHg2": var_add,
    "lead_variant_variance_percent_of_estimated_sbp_variance": var_pct,
    "variance_caveat": "Single lead SNP only; winner's-curse and LD ignored; not the variance explained by the locus.",
    "liftover_forward_plus_strand_position_matches": match_count,
    "liftover_rows_checked": len(lifted),
    "liftover_conversion_strands": sorted(conversion_strands),
}

expression = json.loads(Path("data/raw/gtex_cacna1c_median_expression.json").read_text())["data"]
expr_by_tissue = {r["tissueSiteDetailId"]: r for r in expression}
expr_want = ["Artery_Aorta", "Artery_Coronary", "Artery_Tibial", "Heart_Left_Ventricle", "Whole_Blood"]
summary["gtex_v8_expression"] = {
    "gencode_id": "ENSG00000151067.21",
    "genome_build": "GRCh38/hg38",
    "gene_start": 1_970_786,
    "gene_end": 2_697_950,
    "unit": "TPM (median)",
    "tissues": {t: {"median": expr_by_tissue[t]["median"], "dataset": expr_by_tissue[t]["datasetId"]} for t in expr_want},
    "highest_median_tissues": [{"tissue": r["tissueSiteDetailId"], "median": r["median"]}
                               for r in sorted(expression, key=lambda x: x["median"], reverse=True)[:5]],
    "tissue_count": len(expression),
}

metadata = pd.read_csv("data/raw/eqtl_catalogue_dataset_metadata_r8.tsv", sep="\t")
qtds = ["QTD000131", "QTD000141", "QTD000256", "QTD000356"]
summary["eqtl_metadata"] = {}
for qtd in qtds:
    row = metadata[metadata.dataset_id == qtd].iloc[0]
    summary["eqtl_metadata"][qtd] = {"study": row.study_label, "tissue": row.tissue_label,
                                     "sample_size": int(row.sample_size), "quant_method": row.quant_method,
                                     "study_id": row.study_id}

cac_columns = ["tissue", "qtd", "window", "start", "end", "n_snps", "gwas_min_p", "eqtl_min_p",
               "PP_H0", "PP_H1", "PP_H2", "PP_H3", "PP_H4", "PP_H4_W005", "PP_H4_W030",
               "top_h4_variant", "top_h4_rsid", "top_h4_snp_posterior", "top_h4_gwas_p", "top_h4_eqtl_p"]
summary["coloc_cacna1c"] = cac[cac_columns].to_dict("records")
aorta = cac[(cac.tissue == "Artery_Aorta")]
summary["coloc_ranges"] = {
    "aorta_default_W015_H4_min": float(aorta.PP_H4.min()),
    "aorta_default_W015_H4_max": float(aorta.PP_H4.max()),
    "aorta_all_window_W005_W030_H4_min": float(aorta[["PP_H4_W005", "PP_H4_W030"]].min().min()),
    "aorta_all_window_W005_W030_H4_max": float(aorta[["PP_H4_W005", "PP_H4_W030"]].max().max()),
}

shared = pd.read_csv(TABLES / "coloc/shared_Artery_Aorta_CACNA1C_lead_250kb.tsv", sep="\t")
top = shared[shared.variant == "chr12_2327671_T_C"].iloc[0]
maf_diff = (shared.gwas_maf - shared.eqtl_maf).abs()
summary["aorta_lead_250kb_qc"] = {
    "shared_snps": len(shared),
    "maf_pearson": float(shared.gwas_maf.corr(shared.eqtl_maf)),
    "median_abs_maf_difference": float(maf_diff.median()),
    "maf_difference_gt_0_2": int((maf_diff > 0.2).sum()),
    "top_h4_variant_row": top.to_dict(),
}
controls = coloc[(coloc.tissue == "Artery_Aorta") & (coloc.window == "lead_250kb") & (coloc.n_snps >= 100)]
controls = controls.sort_values("PP_H4", ascending=False).head(8)
summary["aorta_250kb_gene_controls_top_h4"] = controls[["gene_id", "gene_symbol", "PP_H3", "PP_H4"]].to_dict("records")

identity = {}
mol = Chem.MolFromMolFile("data/raw/pubchem_cid4485_nifedipine.sdf", removeHs=False)
identity["pubchem_cid"] = 4485
identity["pubchem_sdf_atoms"] = mol.GetNumAtoms()
identity["rdkit_inchikey"] = Chem.MolToInchiKey(mol)
pdb_chemcomp = json.loads(Path("data/raw/pdb_chemcomp_C5U.json").read_text())
identity["pdb_C5U_inchikey"] = pdb_chemcomp["rcsb_chem_comp_descriptor"]["InChIKey"]
identity["inchikey_match"] = identity["rdkit_inchikey"] == identity["pdb_C5U_inchikey"]
identity["c5u_formula"] = pdb_chemcomp["chem_comp"]["formula"]
identity["rcsb_c5u_nonpolymer_search_total"] = json.loads(Path("analysis/logs/rcsb_C5U_non_polymer_entity.json").read_text())["total_count"]
identity["rcsb_c5u_search_identifiers"] = [r["identifier"] for r in json.loads(Path("analysis/logs/rcsb_C5U_non_polymer_entity.json").read_text())["result_set"]]
summary["drug_identity"] = identity

pocket = json.loads(Path("analysis/tables/cav_pocket_conservation.json").read_text())
mapping = pd.read_csv(TABLES / "nifedipine_pocket_sequence_mapping.tsv", sep="\t")
summary["structure_6jp5"] = {
    "em_resolution_A": json.loads(Path("analysis/logs/pdb_6JP5_entry.json").read_text())["em_3d_reconstruction"][0]["resolution"],
    "rabbit_cav1_1_alignment_identity": pocket["alignment_stats"]["Cav1.1_rabbit"]["identity_over_aligned_pairs"],
    "human_cav1_2_overall_aligned_identity": pocket["alignment_stats"]["Cav1.2_human"]["identity_over_aligned_pairs"],
    "contact_residues_within_5A": pocket["contact_count"],
    "pocket_identity": pocket["pocket_identity"],
    "closest_contacts": mapping[["rabbit_residue", "rabbit_cav1a_pos", "min_distance_A",
                                 "Cav1.2_human_residue", "Cav1.2_human_pos"]].head(5).to_dict("records"),
}
summary["ligand_density"] = json.loads(Path("analysis/tables/ligand_density_summary.json").read_text())
summary["human_cav12_other_dhp_sites"] = json.loads(Path("analysis/tables/human_dhp_site_summary.json").read_text())

root = ET.parse("data/raw/zenodo_1345149_refits.pzfx").getroot()
dose_table = None
for table in root.iter():
    if table.tag.split("}")[-1] != "Table":
        continue
    title = next((c for c in table if c.tag.split("}")[-1] == "Title"), None)
    if title is not None and title.text == "Cav1.2 Nifed":
        dose_table = table
        break
if dose_table is None:
    raise RuntimeError("Cav1.2 Nifed table not found")
xcol = next(c for c in dose_table if c.tag.split("}")[-1] == "XColumn")
ycol = next(c for c in dose_table if c.tag.split("}")[-1] == "YColumn")

def column_values(col):
    sub = next(c for c in col if c.tag.split("}")[-1] == "Subcolumn")
    return [float(c.text) for c in sub if c.tag.split("}")[-1] in ("d", "v") and c.text not in (None, "")]

x_values = column_values(xcol)
y_values = column_values(ycol)
dose = pd.DataFrame({"x_numeric": x_values, "response": y_values})
dose.to_csv(PROOF / "cav12_nifed_pzfx.tsv", sep="\t", index=False)
summary["cav12_functional_summary"] = {
    "source": "Zenodo record 1345149, deposited refits.pzfx, table 'Cav1.2 Nifed'",
    "x_values_numeric": x_values,
    "y_values": y_values,
    "strictly_increasing_response": bool(all(b > a for a, b in zip(y_values, y_values[1:]))),
    "response_min": min(y_values),
    "response_max": max(y_values),
    "x_column_title_present": any(c.tag.split("}")[-1] == "Title" and c.text for c in xcol),
    "ic50_or_kd_estimated": False,
    "reason_no_ic50": "The Prism XML has no explicit X-axis title, and the linked notebook uses conflicting nM/uM labels; replicate-level data and protocol details were not recovered.",
    "notebook_labels_checked": ["Data 2JNB: 1.2 Wt Nifed", "Data 2JNB: 1.2 Wt Nifed se",
                                "Graph Page 3JNB: Nifed (nM) vs 1.2 Wt Nifed", "Fraction Blocked"],
}

summary["software"] = {"python": sys.version.split()[0], "rdkit": Chem.rdBase.rdkitVersion,
                       "pandas": pd.__version__, "numpy": np.__version__}

summary = clean(summary)
out = PROOF / "final_evidence_summary.json"
out.write_text(json.dumps(summary, indent=2, allow_nan=False))
print(json.dumps(summary, indent=2, allow_nan=False))
print(f"\nWROTE {out}")
