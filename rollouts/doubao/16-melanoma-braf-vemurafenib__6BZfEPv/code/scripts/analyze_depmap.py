#!/usr/bin/env python3
"""Mutation-stratified BRAF dependency analysis in DepMap 24Q2."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "depmap_24q2"
OUT = ROOT / "analysis" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

GENES = {
    "BRAF": "BRAF (673)",
    "NRAS": "NRAS (4893)",
    "NF1": "NF1 (4763)",
    "KRAS": "KRAS (3845)",
    "HRAS": "HRAS (3265)",
    "RAF1": "RAF1 (5894)",
    "ARAF": "ARAF (369)",
    "MAP2K1": "MAP2K1 (5604)",
    "MAP2K2": "MAP2K2 (5605)",
    "MAPK1": "MAPK1 (5594)",
    "MAPK3": "MAPK3 (5595)",
}
TRUNCATING = {
    "Nonsense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "Splice_Site",
    "Translation_Start_Site",
    "Nonstop_Mutation",
}


def bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    pvalues = np.asarray(pvalues, dtype=float)
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    adjusted = ranked * len(pvalues) / np.arange(1, len(pvalues) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def welch_ci(x: np.ndarray, y: np.ndarray, confidence: float = 0.95):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    nx, ny = len(x), len(y)
    vx, vy = x.var(ddof=1), y.var(ddof=1)
    se = np.sqrt(vx / nx + vy / ny)
    difference = x.mean() - y.mean()
    df = (vx / nx + vy / ny) ** 2 / ((vx / nx) ** 2 / (nx - 1) + (vy / ny) ** 2 / (ny - 1))
    critical = stats.t.ppf((1 + confidence) / 2, df)
    return difference, se, df, difference - critical * se, difference + critical * se


def main() -> None:
    models = pd.read_csv(RAW / "Model.csv")
    default_profiles = pd.read_csv(RAW / "OmicsDefaultModelProfiles.csv")
    dna_profiles = default_profiles.loc[default_profiles["ProfileType"].eq("dna")].copy()
    if dna_profiles["ModelID"].duplicated().any():
        raise RuntimeError("Duplicate default DNA profiles")

    maf = pd.read_csv(
        RAW / "OmicsSomaticMutationsMAFProfile.maf",
        sep="\t",
        usecols=[
            "Tumor_Sample_Barcode",
            "Hugo_Symbol",
            "Protein_Change",
            "Variant_Classification",
        ],
        low_memory=False,
    )
    maf = maf.merge(
        dna_profiles[["ModelID", "ProfileID"]],
        left_on="Tumor_Sample_Barcode",
        right_on="ProfileID",
        how="inner",
    )

    profiled = set(dna_profiles["ModelID"])
    braf_v600e = set(
        maf.loc[
            maf["Hugo_Symbol"].eq("BRAF") & maf["Protein_Change"].eq("p.V600E"), "ModelID"
        ]
    )
    braf_other = set(
        maf.loc[
            maf["Hugo_Symbol"].eq("BRAF")
            & ~(maf["Protein_Change"].eq("p.V600E"))
            & ~maf["Variant_Classification"].isin({"Silent", "Intron", "3'UTR", "5'UTR", "RNA"}),
            "ModelID",
        ]
    )
    braf_v600_other = set(
        maf.loc[
            maf["Hugo_Symbol"].eq("BRAF")
            & maf["Protein_Change"].str.match(r"p\.V600(?!E)", na=False),
            "ModelID",
        ]
    )
    nras_hotspot = set(
        maf.loc[
            maf["Hugo_Symbol"].eq("NRAS")
            & maf["Protein_Change"].str.match(r"p\.(G12|G13|Q61)", na=False),
            "ModelID",
        ]
    )
    kras_hotspot = set(
        maf.loc[
            maf["Hugo_Symbol"].eq("KRAS")
            & maf["Protein_Change"].str.match(r"p\.(G12|G13|Q61)", na=False),
            "ModelID",
        ]
    )
    hras_hotspot = set(
        maf.loc[
            maf["Hugo_Symbol"].eq("HRAS")
            & maf["Protein_Change"].str.match(r"p\.(G12|G13|Q61)", na=False),
            "ModelID",
        ]
    )
    nf1_lof = set(
        maf.loc[
            maf["Hugo_Symbol"].eq("NF1")
            & maf["Variant_Classification"].isin(TRUNCATING),
            "ModelID",
        ]
    )

    selected_columns = ["Unnamed: 0"] + list(GENES.values())
    gene_effect = pd.read_csv(RAW / "CRISPRGeneEffect.csv", usecols=selected_columns)
    gene_effect = gene_effect.rename(columns={"Unnamed: 0": "ModelID"})

    skin = models.loc[
        models["OncotreeLineage"].eq("Skin")
        & models["OncotreePrimaryDisease"].eq("Melanoma")
        & ~models["OncotreeSubtype"].eq("Acral Melanoma")
    ].copy()
    skin["mutation_profiled"] = skin["ModelID"].isin(profiled)
    skin["BRAF_V600E"] = skin["ModelID"].isin(braf_v600e)
    skin["BRAF_other"] = skin["ModelID"].isin(braf_other) & ~skin["BRAF_V600E"]
    skin["BRAF_V600_other"] = skin["ModelID"].isin(braf_v600_other) & ~skin["BRAF_V600E"]
    skin["BRAF_WT"] = ~skin["ModelID"].isin(braf_v600e | braf_other)
    skin["NRAS_hotspot"] = skin["ModelID"].isin(nras_hotspot) & ~skin["BRAF_V600E"]
    skin["RAS_hotspot"] = skin["ModelID"].isin(nras_hotspot | kras_hotspot | hras_hotspot)
    skin["NF1_LoF"] = skin["ModelID"].isin(nf1_lof)
    skin["genotype_group"] = np.select(
        [
            skin["BRAF_V600E"],
            skin["NRAS_hotspot"],
            skin["BRAF_V600_other"],
            skin["BRAF_other"],
            ~skin["RAS_hotspot"] & ~skin["NF1_LoF"],
        ],
        ["BRAF_V600E", "NRAS_hotspot", "BRAF_V600_other", "BRAF_nonV600_other", "RAS_NF1_WT"],
        default="other_MAPK_altered",
    )

    analysis = skin.loc[skin["mutation_profiled"]].merge(gene_effect, on="ModelID", how="inner")
    analysis.to_csv(OUT / "depmap_skin_model_genotypes.tsv", sep="\t", index=False)

    # Per-model control summaries from the same integrated Chronos matrix.
    all_columns = pd.read_csv(RAW / "CRISPRGeneEffect.csv", nrows=0).columns.tolist()
    essential = pd.read_csv(RAW / "AchillesCommonEssentialControls.csv")["Gene"].tolist()
    nonessential = pd.read_csv(RAW / "AchillesNonessentialControls.csv")["Gene"].tolist()
    essential = [g for g in essential if g in all_columns]
    nonessential = [g for g in nonessential if g in all_columns]
    controls = pd.read_csv(
        RAW / "CRISPRGeneEffect.csv",
        usecols=["Unnamed: 0"] + essential + nonessential,
    ).rename(columns={"Unnamed: 0": "ModelID"})
    controls["common_essential_median"] = controls[essential].median(axis=1)
    controls["nonessential_median"] = controls[nonessential].median(axis=1)
    analysis = analysis.merge(
        controls[["ModelID", "common_essential_median", "nonessential_median"]],
        on="ModelID",
        how="left",
    )

    braf_col = GENES["BRAF"]
    v600e = analysis.loc[analysis["BRAF_V600E"], braf_col].to_numpy()
    non_v600e = analysis.loc[~analysis["BRAF_V600E"], braf_col].to_numpy()
    result = {
        "release": "DepMap 24Q2 Public (figshare article 25880521)",
        "skin_melanoma_models": int(len(skin)),
        "mutation_profiled_with_gene_effect": int(len(analysis)),
        "group_counts": analysis["genotype_group"].value_counts().to_dict(),
        "BRAF_V600E_n": int(len(v600e)),
        "BRAF_nonV600E_n": int(len(non_v600e)),
    }
    difference, se, df, low, high = welch_ci(v600e, non_v600e)
    tstat, pvalue = stats.ttest_ind(v600e, non_v600e, equal_var=False)
    ustat, mwu_p = stats.mannwhitneyu(v600e, non_v600e, alternative="two-sided")
    result["BRAF_V600E_vs_nonV600E"] = {
        "V600E_mean": float(np.mean(v600e)),
        "V600E_median": float(np.median(v600e)),
        "nonV600E_mean": float(np.mean(non_v600e)),
        "nonV600E_median": float(np.median(non_v600e)),
        "mean_difference_V600E_minus_nonV600E": float(difference),
        "difference_standard_error": float(se),
        "welch_df": float(df),
        "ci95_low": float(low),
        "ci95_high": float(high),
        "welch_t": float(tstat),
        "welch_p": float(pvalue),
        "mannwhitney_u": float(ustat),
        "mannwhitney_p": float(mwu_p),
        "auc_BRAF_effect_discriminates_V600E": float(
            roc_auc_score(analysis["BRAF_V600E"], -analysis[braf_col])
        ),
    }

    comparisons = []
    comparison_masks = {
        "BRAF_WT": analysis["BRAF_WT"],
        "NRAS_hotspot": analysis["genotype_group"].eq("NRAS_hotspot"),
        "BRAF_V600_other": analysis["BRAF_V600_other"],
        "BRAF_nonV600_other": analysis["BRAF_other"] & ~analysis["BRAF_V600_other"],
        "RAS_NF1_WT": analysis["genotype_group"].eq("RAS_NF1_WT"),
        "NF1_LoF_not_V600E": analysis["NF1_LoF"] & ~analysis["BRAF_V600E"],
    }
    for group, mask in comparison_masks.items():
        other = analysis.loc[mask, braf_col].to_numpy()
        if len(other) < 3:
            continue
        diff, se, df, low, high = welch_ci(v600e, other)
        tstat, pval = stats.ttest_ind(v600e, other, equal_var=False)
        comparisons.append(
            {
                "comparison": f"V600E_vs_{group}",
                "n_V600E": len(v600e),
                "n_other": len(other),
                "other_mean": float(np.mean(other)),
                "other_median": float(np.median(other)),
                "difference": float(diff),
                "ci95_low": float(low),
                "ci95_high": float(high),
                "welch_p": float(pval),
            }
        )
    adjusted = bh_adjust([row["welch_p"] for row in comparisons])
    for row, qvalue in zip(comparisons, adjusted):
        row["BH_q_across_nonV600E_groups"] = float(qvalue)
    result["pairwise_comparisons"] = comparisons

    pathway_rows = []
    for gene, column in GENES.items():
        for group_name, mask in [
            ("BRAF_V600E", analysis["BRAF_V600E"]),
            ("NRAS_hotspot", analysis["genotype_group"].eq("NRAS_hotspot")),
            ("RAS_NF1_WT", analysis["genotype_group"].eq("RAS_NF1_WT")),
            ("all_nonV600E", ~analysis["BRAF_V600E"]),
        ]:
            values = analysis.loc[mask, column].dropna()
            pathway_rows.append(
                {
                    "gene": gene,
                    "group": group_name,
                    "n": int(len(values)),
                    "mean_gene_effect": float(values.mean()),
                    "median_gene_effect": float(values.median()),
                }
            )
    pathway = pd.DataFrame(pathway_rows)
    pathway.to_csv(OUT / "depmap_mapk_gene_effects.tsv", sep="\t", index=False)

    control_rows = []
    for column in ["common_essential_median", "nonessential_median"]:
        x = analysis.loc[analysis["BRAF_V600E"], column].dropna()
        y = analysis.loc[~analysis["BRAF_V600E"], column].dropna()
        diff, se, df, low, high = welch_ci(x, y)
        tstat, pval = stats.ttest_ind(x, y, equal_var=False)
        control_rows.append(
            {
                "control": column,
                "n_V600E": len(x),
                "n_nonV600E": len(y),
                "mean_V600E": float(x.mean()),
                "mean_nonV600E": float(y.mean()),
                "difference": float(diff),
                "ci95_low": float(low),
                "ci95_high": float(high),
                "welch_p": float(pval),
            }
        )
    result["screen_quality_controls"] = control_rows

    # Transcriptome-wide dependency contrast in the same models.
    genome = pd.read_csv(RAW / "CRISPRGeneEffect.csv")
    genome = genome.rename(columns={"Unnamed: 0": "ModelID"})
    genome = genome.loc[genome["ModelID"].isin(analysis["ModelID"])].copy()
    labels = analysis.set_index("ModelID")["BRAF_V600E"]
    genome["BRAF_V600E"] = genome["ModelID"].map(labels)
    group0 = genome.loc[~genome["BRAF_V600E"]]
    group1 = genome.loc[genome["BRAF_V600E"]]
    genes = [c for c in genome.columns if c not in {"ModelID", "BRAF_V600E"}]
    x = group1[genes].to_numpy(dtype=float)
    y = group0[genes].to_numpy(dtype=float)
    nx, ny = x.shape[0], y.shape[0]
    mean_diff = np.nanmean(x, axis=0) - np.nanmean(y, axis=0)
    vx = np.nanvar(x, axis=0, ddof=1)
    vy = np.nanvar(y, axis=0, ddof=1)
    se = np.sqrt(vx / nx + vy / ny)
    tstat = mean_diff / se
    df = (vx / nx + vy / ny) ** 2 / (
        (vx / nx) ** 2 / (nx - 1) + (vy / ny) ** 2 / (ny - 1)
    )
    pvalues = 2 * stats.t.sf(np.abs(tstat), df)
    qvalues = np.full_like(pvalues, np.nan)
    valid_p = np.isfinite(pvalues)
    qvalues[valid_p] = bh_adjust(pvalues[valid_p])
    contrast = pd.DataFrame(
        {
            "gene_column": genes,
            "mean_effect_V600E": np.nanmean(x, axis=0),
            "mean_effect_nonV600E": np.nanmean(y, axis=0),
            "difference_V600E_minus_nonV600E": mean_diff,
            "t": tstat,
            "welch_df": df,
            "p": pvalues,
            "BH_q": qvalues,
        }
    )
    contrast["gene"] = contrast["gene_column"].str.replace(r" \(\d+\)$", "", regex=True)
    contrast = contrast.sort_values("p").reset_index(drop=True)
    contrast["rank_by_p"] = np.arange(1, len(contrast) + 1)
    contrast.to_csv(OUT / "depmap_transcriptome_wide_BRAFv600e_dependency.tsv", sep="\t", index=False)
    braf_row = contrast.loc[contrast["gene"].eq("BRAF")].iloc[0]
    result["transcriptome_wide"] = {
        "genes_tested": int(len(contrast)),
        "genes_with_finite_test": int(valid_p.sum()),
        "BRAF_rank_by_p": int(braf_row["rank_by_p"]),
        "BRAF_BH_q": float(braf_row["BH_q"]),
        "top20_by_p": contrast.head(20)[["gene", "difference_V600E_minus_nonV600E", "p", "BH_q"]].to_dict("records"),
    }

    with (OUT / "depmap_results.json").open("w") as handle:
        json.dump(result, handle, indent=2)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
