#!/usr/bin/env python3
import json
import re
from pathlib import Path

import pandas as pd
from rdkit import Chem


ROOT = Path("/app")
CHEM = ROOT / "data/raw/chem"
OUT = ROOT / "analysis/tables"
LOG = ROOT / "analysis/logs/chemical_identity_and_assays.log"
FILES = {
    "bempedoic_acid": CHEM / "compound_cid_10472693_property_MolecularFormula_MolecularWeight_CanonicalSMILES_IsomericSMILES_InChIKey_JSON.json",
    "bempedoic_acid_coa": CHEM / "71462327_property_MolecularFormula_MolecularWeight_CanonicalSMILES_IsomericSMILES_InChIKey.json",
    "esp15228": CHEM / "11336822_property_MolecularFormula_MolecularWeight_CanonicalSMILES_IsomericSMILES_InChIKey.json",
}


def formula_dict(formula):
    return {element: int(count or 1) for element, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula)}


def main():
    records = {}
    lines = []
    acid_smiles = None
    for name, path in FILES.items():
        prop = json.loads(path.read_text())["PropertyTable"]["Properties"][0]
        mol = Chem.MolFromSmiles(prop["SMILES"])
        assert mol is not None
        acid_count = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX2H1]")))
        thioester_count = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[SX2]")))
        ketone_count = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[#6][CX3](=O)[#6]")))
        prop.update({
            "record": name,
            "rdkit_num_atoms": mol.GetNumAtoms(),
            "carboxylic_acid_groups": acid_count,
            "thioester_groups": thioester_count,
            "ketone_groups": ketone_count,
        })
        records[name] = prop
        if name == "bempedoic_acid":
            acid_smiles = prop["SMILES"]
        lines.append(
            f"{name}: CID={prop['CID']} formula={prop['MolecularFormula']} MW={prop['MolecularWeight']} "
            f"InChIKey={prop['InChIKey']} carboxylic_acids={acid_count} thioesters={thioester_count} ketones={ketone_count}"
        )

    acid_formula = formula_dict(records["bempedoic_acid"]["MolecularFormula"])
    coa_formula = formula_dict(records["bempedoic_acid_coa"]["MolecularFormula"])
    difference = {element: coa_formula.get(element, 0) - acid_formula.get(element, 0)
                  for element in sorted(set(coa_formula) | set(acid_formula))}
    lines.append("CoA-minus-acid formula difference: " + " ".join(f"{e}{n:+d}" for e, n in difference.items()))
    lines.append("The CoA record has one thioester and one remaining carboxylic acid; the acid has two carboxylic acids and no thioester.")
    lines.append("These are connectivity/identity observations, not evidence that human ACLY forms or binds the CoA species.")

    assay_rows = []
    for name, filename in [("bempedoic_acid", "bempedoic_assaysummary.json"), ("bempedoic_acid_coa", "71462327_assaysummary.json")]:
        table = json.loads((CHEM / filename).read_text())["Table"]
        columns = table["Columns"]["Column"]
        acl_y_rows = []
        targets = []
        for row in table["Row"]:
            values = dict(zip(columns, row["Cell"]))
            assay_rows.append({"record": name, **values})
            target_acc = values.get("Target Accession", "")
            target_gene = values.get("Target GeneID", "")
            assay_name = values.get("Assay Name", "")
            is_acly = target_acc == "P53396" or target_gene == "47" or re.search(r"ATP[ -]citrate lyase|\bACLY\b", assay_name, re.I)
            if is_acly:
                acl_y_rows.append(values.get("AID"))
            if target_acc or target_gene:
                targets.append((target_acc, target_gene))
        lines.append(f"PubChem assay summary {name}: {len(table['Row'])} rows; ACLY accession/gene/assay-name matches={len(acl_y_rows)}; rows with any target accession/gene={len(targets)}")
    (OUT / "pubchem_bempedoic_assay_rows.tsv").write_text("") if not assay_rows else None
    pd.DataFrame(assay_rows).to_csv(OUT / "pubchem_bempedoic_assay_rows.tsv", sep="\t", index=False)
    protein_rows = []
    for accession, gene in [("P53396", "ACLY"), ("O14975", "SLC27A2"), ("P33121", "ACSL1"), ("Q9ULC5", "ACSL5")]:
        protein = json.loads((ROOT / "data/raw/proteins" / f"{accession}.json").read_text())
        description = protein.get("proteinDescription", {})
        recommended = description.get("recommendedName", {}).get("fullName", {}).get("value", "")
        alternatives = [x.get("fullName", {}).get("value", "") for x in description.get("alternativeNames", [])]
        protein_rows.append({
            "accession": accession,
            "gene": gene,
            "entry_name": protein.get("uniProtkbId"),
            "organism": protein.get("organism", {}).get("scientificName"),
            "length_aa": protein.get("sequence", {}).get("length"),
            "recommended_name": recommended,
            "alternative_names": "; ".join(alternatives),
        })
    pd.DataFrame(protein_rows).to_csv(OUT / "uniprot_candidate_enzyme_identities.tsv", sep="\t", index=False)
    (OUT / "chemical_identity.json").write_text(json.dumps(records, indent=2) + "\n")
    LOG.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
