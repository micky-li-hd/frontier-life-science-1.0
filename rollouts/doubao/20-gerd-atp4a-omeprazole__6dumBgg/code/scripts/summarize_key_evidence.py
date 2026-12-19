import json
from pathlib import Path

import pandas as pd

ROOT = Path(".")
RESULTS = ROOT / "analysis/results"

cells = pd.read_csv(RESULTS / "scrna_selected_cell_counts.tsv.gz", sep="\t")
sample_rows = []
for (gsm, patient, region), sub in cells.groupby(["gsm", "patient", "region"]):
    sample_rows.append({
        "gsm": gsm,
        "patient": patient,
        "region": region,
        "qc_cells": len(sub),
        "ATP4A_positive": int((sub.ATP4A > 0).sum()),
        "ATP4A_ATP4B_double_positive": int(((sub.ATP4A > 0) & (sub.ATP4B > 0)).sum()),
        "ATP4A_ATP4B_high_double_positive": int(((sub.ATP4A >= 2) & (sub.ATP4B >= 2)).sum()),
        "zero_ATP4A_ATP4B_counts": int(((sub.ATP4A == 0) & (sub.ATP4B == 0)).sum()),
    })
sample_counts = pd.DataFrame(sample_rows)
sample_counts.to_csv(RESULTS / "scrna_sample_cell_counts.tsv", sep="\t", index=False)

groups = pd.read_csv(RESULTS / "scrna_group_statistics.tsv", sep="\t")
genes = [c[:-len("_detect_frac")] for c in groups.columns if c.endswith("_detect_frac")]
pooled_rows = []
for group_name in ["ATP4A_ATP4B_high", "other_epithelial"]:
    sub = groups[groups.group == group_name]
    n_total = int(sub.n_cells.sum())
    for gene in genes:
        detected = float((sub.n_cells * sub[f"{gene}_detect_frac"]).sum())
        pooled_rows.append({
            "group": group_name,
            "gene": gene,
            "n_cells": n_total,
            "detected_cells": round(detected),
            "pooled_detect_frac": detected / n_total if n_total else None,
        })
pooled = pd.DataFrame(pooled_rows)
pooled.to_csv(RESULTS / "scrna_pooled_detection.tsv", sep="\t", index=False)

patient_rows = []
for (patient, group_name), sub in groups[groups.group.isin(["ATP4A_ATP4B_high", "other_epithelial"])].groupby(["patient", "group"]):
    n_total = int(sub.n_cells.sum())
    row = {"patient": patient, "group": group_name, "n_cells": n_total}
    for gene in ["ATP4A", "ATP4B", "HRH2", "CCKBR", "CHRM3", "KCNQ1", "KCNE2"]:
        detected = float((sub.n_cells * sub[f"{gene}_detect_frac"]).sum())
        row[f"{gene}_detect_frac"] = detected / n_total if n_total else None
    patient_rows.append(row)
patient_pooled = pd.DataFrame(patient_rows)
patient_pooled.to_csv(RESULTS / "scrna_patient_detection.tsv", sep="\t", index=False)

study = json.load(open("data/clinicaltrials/NCT01077076.json"))
protocol = study["protocolSection"]
results = study["resultsSection"]
outcome = next(
    o for o in results["outcomeMeasuresModule"]["outcomeMeasures"]
    if o["title"].startswith("Percent Time With Intragastric pH>4")
)
group_names = {g["id"]: g["title"] for g in outcome["groups"]}
values = {}
measurement_rows = []
for classification in outcome["classes"]:
    for category in classification["categories"]:
        for measurement in category["measurements"]:
            group = group_names[measurement["groupId"]]
            value = float(measurement["value"])
            spread = float(measurement["spread"])
            values[group] = {"mean": value, "sd": spread}
            measurement_rows.append({
                "nct": "NCT01077076",
                "group": group,
                "mean_percent_time_pH_gt4_first_4h_day4": value,
                "sd": spread,
                "unit": outcome["unitOfMeasure"],
                "time_frame": outcome["timeFrame"],
            })
pd.DataFrame(measurement_rows).to_csv(RESULTS / "nct01077076_pd.tsv", sep="\t", index=False)
prilosec = values["Prilosec OTC Tablets"]["mean"]
placebo = values["Placebo Capsules"]["mean"]
zegerid = values["Zegerid OTC Capsules"]["mean"]
design = {
    "nct": "NCT01077076",
    "official_title": protocol["identificationModule"]["officialTitle"],
    "allocation": protocol["designModule"]["designInfo"]["allocation"],
    "intervention_model": protocol["designModule"]["designInfo"]["interventionModel"],
    "masking": protocol["designModule"]["designInfo"]["maskingInfo"]["masking"],
    "enrollment_actual": protocol["designModule"]["enrollmentInfo"]["count"],
    "healthy_volunteers": protocol["eligibilityModule"]["healthyVolunteers"],
    "primary_outcome": outcome["title"],
    "population_description": outcome.get("populationDescription"),
    "denominators": outcome.get("denoms"),
    "means": values,
    "prilosec_minus_placebo_percentage_points": prilosec - placebo,
    "zegerid_minus_placebo_percentage_points": zegerid - placebo,
    "paired_p_value": None,
    "paired_inference_note": "Subject-level crossover contrasts and period effects are unavailable; no paired p-value or CI was calculated from aggregate means and SDs.",
}
with open(RESULTS / "nct01077076_design.json", "w") as handle:
    json.dump(design, handle, indent=2)

identity = {}
for gene, accession in [("ATP4A", "P20648"), ("ATP4B", "P51164")]:
    uniprot = json.load(open(f"data/uniprot/{accession}.json"))
    ensembl = json.load(open(f"data/uniprot/{gene}_ensembl.json"))
    identity[gene] = {
        "uniprot": accession,
        "length_aa": uniprot["sequence"]["length"],
        "ensembl_gene": ensembl["id"],
        "chromosome": ensembl["seq_region_name"],
        "start_grch38": ensembl["start"],
        "end_grch38": ensembl["end"],
        "assembly": ensembl["assembly_name"],
    }
pubchem = json.load(open("data/pubchem/omeprazole_props.json"))["PropertyTable"]["Properties"][0]
identity["omeprazole"] = pubchem
with open(RESULTS / "identity_checks.json", "w") as handle:
    json.dump(identity, handle, indent=2)

print(sample_counts.to_string(index=False))
print("\nPooled detection for selected genes:")
print(pooled[pooled.gene.isin(["ATP4A", "ATP4B", "HRH2", "CCKBR", "CHRM3", "KCNQ1", "KCNE2"])].to_string(index=False))
print("\nPatient-level detection:")
print(patient_pooled[patient_pooled.group == "ATP4A_ATP4B_high"].to_string(index=False))
print("\nTrial:")
print(json.dumps(design, indent=2))
print("\nIdentity:")
print(json.dumps(identity, indent=2))
