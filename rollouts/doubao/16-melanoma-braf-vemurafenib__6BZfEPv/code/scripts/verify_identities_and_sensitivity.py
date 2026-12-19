#!/usr/bin/env python3
"""Verify ligand/cell-line identities and conservative GEO score tests."""

import json
import re
from pathlib import Path

import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
TABLES = ROOT / "analysis" / "tables"


def main() -> None:
    properties = json.loads((RAW / "pubchem" / "vemurafenib_properties.json").read_text())
    pubchem = properties["PropertyTable"]["Properties"][0]
    component_lines = (RAW / "structures" / "032.cif").read_text().splitlines()
    inchikey_lines = [line for line in component_lines if line.startswith("032 InChIKey")]
    pdb_inchikey = None
    for line in inchikey_lines:
        match = re.search(r"GPXBXXGIAQBQNI-UHFFFAOYSA-N", line)
        if match:
            pdb_inchikey = match.group(0)
    formula_line = next(line for line in component_lines if line.startswith("_chem_comp.formula "))
    pdb_formula = re.search(r'"([^"]+)"', formula_line).group(1).replace(" ", "")

    structure_contacts = json.loads((TABLES / "structure_contacts.json").read_text())
    structure_ligand_copies = {
        entry: len(payload["ligands"]) for entry, payload in structure_contacts.items()
    }

    models = pd.read_csv(
        RAW / "depmap_24q2" / "Model.csv",
        usecols=["ModelID", "CellLineName", "StrippedCellLineName"],
    )
    selected_models = models.loc[models["ModelID"].isin(["ACH-000219", "ACH-000644"])]
    profiles = pd.read_csv(RAW / "depmap_24q2" / "OmicsDefaultModelProfiles.csv")
    dna = profiles.loc[profiles["ProfileType"].eq("dna")]
    selected_profiles = selected_models.merge(dna, on="ModelID", how="left")
    maf = pd.read_csv(
        RAW / "depmap_24q2" / "OmicsSomaticMutationsMAFProfile.maf",
        sep="\t",
        usecols=["Tumor_Sample_Barcode", "Hugo_Symbol", "Protein_Change", "Variant_Classification"],
        low_memory=False,
    )
    profile_to_model = dict(zip(selected_profiles["ProfileID"], selected_profiles["ModelID"]))
    mutations = maf.loc[
        maf["Tumor_Sample_Barcode"].isin(profile_to_model)
        & maf["Hugo_Symbol"].isin(["BRAF", "NRAS", "KRAS", "HRAS", "NF1"])
    ].copy()
    mutations["ModelID"] = mutations["Tumor_Sample_Barcode"].map(profile_to_model)

    cell_lines = []
    for row in selected_profiles.itertuples(index=False):
        calls = mutations.loc[mutations["ModelID"].eq(row.ModelID)]
        braf = calls.loc[calls["Hugo_Symbol"].eq("BRAF")]
        cell_lines.append(
            {
                "ModelID": row.ModelID,
                "CellLineName": row.CellLineName,
                "StrippedCellLineName": row.StrippedCellLineName,
                "default_DNA_profile": row.ProfileID,
                "BRAF_protein_changes": braf["Protein_Change"].tolist(),
                "MAPK_gene_calls": calls[
                    ["Hugo_Symbol", "Protein_Change", "Variant_Classification"]
                ].to_dict("records"),
            }
        )

    geo = {}
    for accession in ["GSE42872", "GSE50649"]:
        scores = pd.read_csv(TABLES / f"{accession}_ERK_core_sample_scores.tsv", sep="\t")
        control = scores.loc[scores["group"].eq("control"), "core_mean_log2"].to_numpy()
        treated = scores.loc[scores["group"].eq("treated"), "core_mean_log2"].to_numpy()
        paired = stats.ttest_rel(treated, control)
        welch = stats.ttest_ind(treated, control, equal_var=False)
        geo[accession] = {
            "n_control": len(control),
            "n_treated": len(treated),
            "control_mean": float(control.mean()),
            "treated_mean": float(treated.mean()),
            "difference": float(treated.mean() - control.mean()),
            "paired_t": float(paired.statistic),
            "paired_p": float(paired.pvalue),
            "welch_t": float(welch.statistic),
            "welch_p": float(welch.pvalue),
        }

    result = {
        "chemical_identity": {
            "pubchem_cid": pubchem["CID"],
            "pubchem_formula": pubchem["MolecularFormula"],
            "pubchem_inchikey": pubchem["InChIKey"],
            "pdb_032_formula": pdb_formula,
            "pdb_032_inchikey": pdb_inchikey,
            "formula_match": pdb_formula == pubchem["MolecularFormula"],
            "inchikey_match": pdb_inchikey == pubchem["InChIKey"],
            "ligand_copies_in_analyzed_structures": structure_ligand_copies,
        },
        "geo_cell_line_genotypes": cell_lines,
        "geo_core_score_sensitivity": geo,
    }
    (TABLES / "identity_and_sensitivity.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
