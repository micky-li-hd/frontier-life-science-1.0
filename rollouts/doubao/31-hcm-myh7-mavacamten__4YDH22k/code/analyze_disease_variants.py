#!/usr/bin/env python3
"""Integrate HCM assertions, VEP, gnomAD counts, protein domains and drug contacts."""
import csv
import json
import re
from collections import Counter
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "analysis" / "tables"
from genomic_config import (MOTOR_START, MOTOR_END, UNIPROT_LENGTH, UNIPROT_ACCESSION,
                            PROTEIN_NAME, BETA_ISOFORM_NAME)
rows = json.loads((TABLES / "clinvar_hcm_assertions.json").read_text())
vep_all = json.loads((TABLES / "clinvar_vep_canonical.json").read_text())

locus = {}
for row in rows:
    if not (row["start"] == row["end"] and len(row["risk_allele"]) == 1
            and row["risk_allele"] in "ACGT"):
        continue
    key = (row["start"], row["risk_allele"])
    entry = locus.setdefault(key, {"groups": set(), "rcvs": set(), "variant_ids": set()})
    entry["groups"].add(row["group"])
    if row["rcv"]:
        entry["rcvs"].add(row["rcv"])
    entry["variant_ids"].add(row["variant_id"])

gnomad = {}
with (TABLES / "gnomad_myh7_canonical.tsv").open() as handle:
    for rec in csv.DictReader(handle, delimiter="\t"):
        key = (int(rec["pos"]), rec["alt"])
        if key not in gnomad or (gnomad[key]["filter"] != "PASS" and rec["filter"] == "PASS"):
            gnomad[key] = rec

records = []
for (pos, alt), entry in locus.items():
    rec = gnomad.get((pos, alt), {})
    groups = entry["groups"]
    if "P/LP" in groups:
        analysis_group = "P/LP (any)"
    elif "B/LB" in groups:
        analysis_group = "B/LB without P/LP"
    elif groups == {"VUS"}:
        analysis_group = "VUS only"
    else:
        analysis_group = "other/conflicting"
    vep = vep_all[f"{pos}:{alt}"]
    pp = vep.get("protein_start")
    protein_pos = int(pp) if isinstance(pp, int) and vep.get("protein_end") == pp else None
    ac = int(rec["AC"]) if rec.get("AC", "") not in {"", "."} else None
    an = int(rec["AN"]) if rec.get("AN", "") not in {"", "."} else None
    af = float(rec["AF"]) if rec.get("AF", "") not in {"", "."} else None
    nhomalt = int(rec["nhomalt"]) if rec.get("nhomalt", "") not in {"", "."} else None
    terms = vep["consequence_terms"]
    records.append({
        "pos": pos, "alt": alt, "groups": ";".join(sorted(groups)),
        "analysis_group": analysis_group, "n_rcvs": len(entry["rcvs"]),
        "variant_ids": ";".join(sorted(entry["variant_ids"])),
        "in_gnomad_sites": bool(rec), "AC": ac, "AN": an, "AF": af, "nhomalt": nhomalt,
        "filter": rec.get("filter", ""), "consequence": ",".join(terms),
        "is_missense": "missense_variant" in terms,
        "is_lof": bool({"stop_gained", "frameshift_variant", "splice_donor_variant",
                        "splice_acceptor_variant"} & set(terms)),
        "hgvsp": vep.get("hgvsp", ""), "protein_position": protein_pos,
        "amino_acids": vep.get("amino_acids", ""), "hgvsc": vep.get("hgvsc", ""),
    })

df = pd.DataFrame(records)
df.to_csv(TABLES / "hcm_locus_alleles_integrated.tsv", sep="\t", index=False)
summary = {
    "reference": {
        "uniprot": UNIPROT_ACCESSION,
        "protein_name": PROTEIN_NAME,
        "beta_isoform_name": BETA_ISOFORM_NAME,
        "protein_length": UNIPROT_LENGTH,
        "motor_start": MOTOR_START,
        "motor_end": MOTOR_END,
    }
}
print("reference:", summary["reference"])
print("unique single-base HCM locus/alt alleles:", len(df))
print("assertion-group overlap:", Counter(df["groups"]).most_common())

for group in ["P/LP (any)", "B/LB without P/LP", "VUS only", "other/conflicting"]:
    sub = df[df.analysis_group == group]
    miss = sub[sub.is_missense]
    print(f"\n{group}: all={len(sub)}, missense={len(miss)}, predicted_LoF={int(sub.is_lof.sum())}")
    for label, subset in [("all", sub), ("missense", miss)]:
        matched = subset[subset.in_gnomad_sites]
        positive = subset[subset.AC.fillna(0) > 0]
        print(f"  {label}: n={len(subset)}; site records={len(matched)}; AC>0={len(positive)}; "
              f"no positive AC={len(subset)-len(positive)}; AC=0 site records={int((matched.AC == 0).sum())}")
        if len(matched):
            print(f"    AC sum={int(matched.AC.sum())}; max AC={int(matched.AC.max())}; "
                  f"max AF={matched.AF.max():.8g}; max nhomalt={int(matched.nhomalt.max())}; "
                  f"median AC among site records={matched.AC.median():.3g}")
        if label == "missense":
            summary[group] = {
                "all_n": int(len(sub)), "missense_n": int(len(miss)),
                "lof_n": int(sub.is_lof.sum()), "missense_site_records": int(len(matched)),
                "missense_ac_positive": int(len(positive)),
                "missense_no_positive_ac": int(len(subset)-len(positive)),
                "missense_ac_zero_site_records": int((matched.AC == 0).sum()),
                "missense_max_AC": int(matched.AC.max()) if len(matched) else None,
                "missense_max_AF": float(matched.AF.max()) if len(matched) else None,
                "missense_max_nhomalt": int(matched.nhomalt.max()) if len(matched) else None,
                "missense_sum_AC": int(matched.AC.sum()) if len(matched) else None,
            }

plp_m = df[(df.analysis_group == "P/LP (any)") & df.is_missense]
blb_m = df[(df.analysis_group == "B/LB without P/LP") & df.is_missense]
vus_m = df[(df.analysis_group == "VUS only") & df.is_missense]

for name, a, b in [("P/LP vs B/LB", plp_m, blb_m), ("P/LP vs VUS", plp_m, vus_m)]:
    a_pos = int((a.AC.fillna(0) > 0).sum())
    b_pos = int((b.AC.fillna(0) > 0).sum())
    table = [[a_pos, len(a)-a_pos], [b_pos, len(b)-b_pos]]
    odds, pval = fisher_exact(table)
    print(f"\nMissense AC>0 vs zero/missing site, {name}: {table} OR={odds:.4g} p={pval:.4g}")
    a_match = a[a.in_gnomad_sites]
    b_match = b[b.in_gnomad_sites]
    if len(a_match) and len(b_match):
        u, pu = mannwhitneyu(a_match.AC, b_match.AC, alternative="two-sided")
        print(f"  Mann-Whitney AC among site records: n={len(a_match)}/{len(b_match)}, p={pu:.4g}")
    summary[name] = {"table_ac_positive_vs_zero_or_absent": table, "odds_ratio": odds,
                     "p": pval, "mannwhitney_site_ac_p": pu if len(a_match) and len(b_match) else None}

# Domain distribution at unique residues, not repeated nucleotide alleles.
residue_sets = {}
for name, sub in [("P/LP", plp_m), ("B/LB", blb_m), ("VUS", vus_m)]:
    positions = sub.protein_position.dropna().astype(int)
    residues = set(positions)
    motor = {p for p in residues if MOTOR_START <= p <= MOTOR_END}
    print(f"\n{name} missense: alleles={len(sub)}, resolved residues={len(residues)}, "
          f"motor alleles={int(positions.between(MOTOR_START, MOTOR_END).sum())}, motor residues={len(motor)}")
    residue_sets[name] = residues
    summary[f"{name}_domains"] = {
        "alleles": int(len(sub)), "residues": len(residues), "motor_residues": len(motor),
        "motor_fraction": len(motor) / len(residues) if residues else None,
        "top_allele_counts": Counter(positions).most_common(15),
    }

# Independent rare-population-missense background from gnomAD itself.
background = []
plp_keys = set(zip(plp_m.pos, plp_m.alt))
with (TABLES / "gnomad_myh7_canonical.tsv").open() as handle:
    for rec in csv.DictReader(handle, delimiter="\t"):
        terms = rec["vep_consequence"].split(",")
        if "missense_variant" not in terms or not rec["protein_position"].isdigit():
            continue
        if rec["filter"] != "PASS" or not rec["AC"] or int(rec["AC"]) <= 0:
            continue
        if not rec["AF"] or float(rec["AF"]) >= 1e-4:
            continue
        key = (int(rec["pos"]), rec["alt"])
        if key in plp_keys:
            continue
        background.append(int(rec["protein_position"]))
bg_residues = set(background)
residue_sets["gnomAD rare missense"] = bg_residues
bg_motor = {p for p in bg_residues if MOTOR_START <= p <= MOTOR_END}
print(f"\ngnomAD rare PASS missense background: alleles={len(background)}, residues={len(bg_residues)}, "
      f"motor residues={len(bg_motor)}")
summary["gnomad_background"] = {"alleles": len(background), "residues": len(bg_residues),
                                "motor_residues": len(bg_motor)}
for name, other in [("P/LP", "VUS")]:
    a = residue_sets[name]
    b = residue_sets[other]
    a_motor = sum(MOTOR_START <= pos <= MOTOR_END for pos in a)
    b_motor = sum(MOTOR_START <= pos <= MOTOR_END for pos in b)
    table = [[a_motor, len(a)-a_motor], [b_motor, len(b)-b_motor]]
    odds, pval = fisher_exact(table)
    print(f"Motor residue enrichment {name} vs {other}: {table} OR={odds:.4g} p={pval:.4g}")
    summary[f"motor_fisher_{name}_vs_{other}"] = {
        "table": table, "odds_ratio": odds, "p": pval}

for name in ["P/LP", "B/LB", "VUS"]:
    residues = residue_sets[name]
    if not residues:
        continue
    a_motor = sum(MOTOR_START <= p <= MOTOR_END for p in residues)
    a_out = len(residues) - a_motor
    b_motor = sum(MOTOR_START <= p <= MOTOR_END for p in bg_residues)
    b_out = len(bg_residues) - b_motor
    odds, pval = fisher_exact([[a_motor, a_out], [b_motor, b_out]])
    print(f"Motor residue enrichment {name} vs gnomAD rare: [[{a_motor},{a_out}],"
          f"[{b_motor},{b_out}]] OR={odds:.4g} p={pval:.4g}")
    summary[f"motor_fisher_{name}_vs_gnomad"] = {
        "table": [[a_motor, a_out], [b_motor, b_out]], "odds_ratio": odds, "p": pval}

contact_data = json.loads((TABLES / "structure_contacts.json").read_text())
contact_counts = Counter()
for structure in contact_data:
    if structure["pdb_id"] in {"9GZ1", "9GZ2", "9YP9", "9YR7"}:
        contact_counts.update({c["number"] for c in structure["contacts_5A"]})
contact_residues = set(contact_counts)
contact_plp = plp_m[plp_m.protein_position.isin(contact_residues)]
print("\ncontact residues observed in at least one human structure:", sorted(contact_residues))
print("structures per contact residue:", dict(sorted(contact_counts.items())))
print("P/LP missense alleles at contact residues:", len(contact_plp))
print(contact_plp[["pos", "alt", "protein_position", "hgvsp", "n_rcvs", "AC", "AF"]].to_string(index=False))
summary["pocket"] = {
    "residue_structure_counts": dict(sorted(contact_counts.items())),
    "plp_missense_alleles": int(len(contact_plp)),
    "plp_locus_alleles": contact_plp[["pos", "alt", "protein_position", "hgvsp", "AC", "AF"]].to_dict("records"),
}

constraint = json.loads((ROOT / "data/raw/gnomad_MYH7_constraint.json").read_text())
summary["constraint"] = constraint["data"]["gene"]["gnomad_constraint"]
print("\nconstraint:", summary["constraint"])
(TABLES / "disease_summary.json").write_text(json.dumps(summary, indent=2))
