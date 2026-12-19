#!/usr/bin/env python3
"""Measure recovery of input-enriched PA codon alleles after viral passage."""
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "analysis/data"
RES = ROOT / "analysis/results"
CODONS = range(1, 248)
CORE = {41, 80, 108, 119, 134}
THRESHOLDS = {
    "strict": {"min_count": 12, "min_input_freq": 0.002, "wt_multiplier": 5, "min_excess": 0.001},
    "base": {"min_count": 8, "min_input_freq": 0.001, "wt_multiplier": 3, "min_excess": 0.0005},
    "loose": {"min_count": 5, "min_input_freq": 0.0005, "wt_multiplier": 2, "min_excess": 0.0002},
}

run_rows = list(csv.DictReader(open(DATA / "ena_PRJNA1068360_runs.tsv"), delimiter="\t"))
metadata = {
    "SRR35949762": {"run": "SRR35949762", "condition": "mutant_plasmid", "drug": False,
                    "passage": 0, "replicate": 0},
    "SRR35949763": {"run": "SRR35949763", "condition": "WT_plasmid", "drug": False,
                    "passage": 0, "replicate": 0},
}
for row in run_rows:
    match = re.search(r"Lib1-3-(.+?)-P(\d)passage-(\d)", row["sample_alias"])
    if not match:
        continue
    condition, passage, replicate = match.groups()
    metadata[row["run_accession"]] = {
        "run": row["run_accession"], "condition": condition,
        "drug": condition != "NO", "passage": int(passage), "replicate": int(replicate),
    }

libraries = {}
for run in metadata:
    path = RES / f"dms_codons/{run}_CA.json"
    if path.exists():
        libraries[run] = json.load(open(path))


def codon_data(library, position):
    entry = library["positions"][position - 1]
    coverage = sum(entry["codon_counts"].values())
    return entry["ref_codon"], coverage, entry["codon_counts"]


def classify(codon, reference):
    if codon == reference:
        return "reference"
    amino_acid = str(Seq(codon).translate())
    reference_amino_acid = str(Seq(reference).translate())
    if amino_acid == "*":
        return "nonsense"
    if amino_acid == reference_amino_acid:
        return "synonymous"
    return "missense"


candidate_alleles = []
for position in CODONS:
    reference, input_coverage, input_counts = codon_data(libraries["SRR35949762"], position)
    _, wt_coverage, wt_counts = codon_data(libraries["SRR35949763"], position)
    for codon, input_count in input_counts.items():
        if codon == reference:
            continue
        input_frequency = input_count / input_coverage
        wt_frequency = wt_counts.get(codon, 0) / wt_coverage
        candidate_alleles.append({
            "position": position, "codon": codon,
            "class": classify(codon, reference),
            "input_count": input_count, "input_coverage": input_coverage,
            "input_frequency": input_frequency, "wt_frequency": wt_frequency,
        })

selection_rows = []
allele_rows = []
summary = {"thresholds": {}, "i38": []}
for threshold, settings in THRESHOLDS.items():
    selected = [
        allele for allele in candidate_alleles
        if allele["input_count"] >= settings["min_count"]
        and allele["input_frequency"] >= settings["min_input_freq"]
        and allele["input_frequency"] >= max(
            settings["wt_multiplier"] * allele["wt_frequency"], settings["min_excess"]
        )
    ]
    groups = {
        "synonymous": [(a["position"], a["codon"]) for a in selected if a["class"] == "synonymous"],
        "missense_other": [(a["position"], a["codon"]) for a in selected
                           if a["class"] == "missense" and a["position"] not in CORE],
        "missense_core": [(a["position"], a["codon"]) for a in selected
                          if a["class"] == "missense" and a["position"] in CORE],
        "nonsense": [(a["position"], a["codon"]) for a in selected if a["class"] == "nonsense"],
    }
    threshold_summary = {"selected_alleles": {name: len(items) for name, items in groups.items()},
                         "samples": {}}
    input_frequencies = {}
    for group, items in groups.items():
        count = sum(codon_data(libraries["SRR35949762"], position)[2].get(codon, 0)
                    for position, codon in items)
        coverage = sum(codon_data(libraries["SRR35949762"], position)[1]
                       for position, codon in items)
        input_frequencies[group] = count / coverage
        threshold_summary.setdefault("input", {})[group] = {
            "count": count, "coverage_exposure": coverage, "frequency": count / coverage,
        }
        for allele in selected:
            if (allele["position"], allele["codon"]) in items and group in {
                "nonsense", "missense_core", "synonymous"
            }:
                allele_rows.append({"threshold": threshold, "group": group, **allele})
    for run, sample_meta in metadata.items():
        if run not in libraries:
            continue
        sample_result = dict(sample_meta)
        for group, items in groups.items():
            count = sum(codon_data(libraries[run], position)[2].get(codon, 0)
                        for position, codon in items)
            coverage = sum(codon_data(libraries[run], position)[1]
                           for position, codon in items)
            frequency = count / coverage if coverage else float("nan")
            recovery = frequency / input_frequencies[group]
            sample_result[group + "_count"] = count
            sample_result[group + "_coverage_exposure"] = coverage
            sample_result[group + "_frequency"] = frequency
            sample_result[group + "_recovery"] = recovery
        sample_result["nonsense_over_synonymous_recovery"] = (
            sample_result["nonsense_recovery"] / sample_result["synonymous_recovery"]
        )
        selection_rows.append({"threshold": threshold, **sample_result})
        threshold_summary["samples"][run] = sample_result
    early_no_drug = [
        result for result in threshold_summary["samples"].values()
        if not result["drug"] and result["passage"] in {1, 2}
    ]
    threshold_summary["early_no_drug_ranges"] = {
        group: {
            "min_recovery": min(row[group + "_recovery"] for row in early_no_drug),
            "max_recovery": max(row[group + "_recovery"] for row in early_no_drug),
        }
        for group in groups
    }
    summary["thresholds"][threshold] = threshold_summary

for run, sample_meta in metadata.items():
    if run not in libraries:
        continue
    reference, coverage, counts = codon_data(libraries[run], 38)
    threonine = sum(count for codon, count in counts.items()
                    if str(Seq(codon).translate()) == "T")
    valine = sum(count for codon, count in counts.items()
                 if str(Seq(codon).translate()) == "V")
    methionine = sum(count for codon, count in counts.items()
                     if str(Seq(codon).translate()) == "M")
    summary["i38"].append({
        **sample_meta, "coverage": coverage, "threonine_count": threonine,
        "threonine_frequency": threonine / coverage, "aca_count": counts.get("ACA", 0),
        "valine_frequency": valine / coverage, "methionine_frequency": methionine / coverage,
    })

with open(RES / "dms_allele_recovery.csv", "w", newline="") as handle:
    keys = list(selection_rows[0])
    writer = csv.DictWriter(handle, fieldnames=keys)
    writer.writeheader()
    writer.writerows(selection_rows)
with open(RES / "dms_selected_alleles.csv", "w", newline="") as handle:
    keys = ["threshold", "group", "position", "codon", "class", "input_count",
            "input_coverage", "input_frequency", "wt_frequency"]
    writer = csv.DictWriter(handle, fieldnames=keys)
    writer.writeheader()
    writer.writerows(allele_rows)
with open(RES / "dms_i38_substitutions.csv", "w", newline="") as handle:
    keys = list(summary["i38"][0])
    writer = csv.DictWriter(handle, fieldnames=keys)
    writer.writeheader()
    writer.writerows(summary["i38"])
with open(RES / "dms_selection_summary.json", "w") as handle:
    json.dump(summary, handle, indent=2)

for threshold in THRESHOLDS:
    info = summary["thresholds"][threshold]
    print(threshold, "alleles", info["selected_alleles"])
    print(" input", {key: round(value["frequency"], 7) for key, value in info["input"].items()})
    print(" early no-drug recovery ranges", json.dumps(info["early_no_drug_ranges"]))
print("\nI38 substitutions")
for row in sorted(summary["i38"], key=lambda row: (row["passage"], row["condition"], row["replicate"])):
    if row["passage"] == 0:
        continue
    print(row["run"], "P" + str(row["passage"]), "rep" + str(row["replicate"]), row["condition"],
          "I38T", row["threonine_count"], row["coverage"], f"{row['threonine_frequency']:.6f}",
          "I38M", f"{row['methionine_frequency']:.6f}")
