#!/usr/bin/env python3
"""Recompute selected numeric ClinicalTrials.gov results without using narrative conclusions."""

import json
from pathlib import Path

from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"


def load(nct):
    return json.load((RAW / f"{nct}.json").open())["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]


def group_map(outcome):
    return {group["id"]: group["title"] for group in outcome.get("groups", [])}


def denominator(outcome, group_id):
    for denom in outcome.get("denoms", []):
        for count in denom.get("counts", []):
            if count["groupId"] == group_id:
                return int(count["value"])
    return None


def measurements(outcome):
    values = {}
    for klass in outcome.get("classes", []):
        for category in klass.get("categories", []):
            for measurement in category.get("measurements", []):
                values[measurement["groupId"]] = {
                    "value": float(measurement["value"]) if measurement.get("value") not in (None, "") else None,
                    "spread": float(measurement["spread"]) if measurement.get("spread") not in (None, "") else None,
                }
    return values


result = {"source": "ClinicalTrials.gov results JSON; outcome descriptions and narratives not used"}

outcomes = load("NCT03548220")
hb_response = next(o for o in outcomes if o["title"].startswith("Percentage of Participants Achieving a Hemoglobin (Hb) Response"))
groups = group_map(hb_response)
values = measurements(hb_response)
response_rows = []
for group_id, title in groups.items():
    n = denominator(hb_response, group_id)
    percent = values[group_id]["value"]
    # The table posts a percentage and integer denominator. For these values (0 and 40 at n=40),
    # multiplication recovers exact integer responder counts.
    responders = round(n * percent / 100) if n is not None and percent is not None else None
    response_rows.append({"group": title, "n": n, "percent": percent, "derived_responders": responders})
by_title = {row["group"]: row for row in response_rows}
placebo = next(row for title, row in by_title.items() if title.startswith("Placebo"))
active = next(row for title, row in by_title.items() if title.startswith("Experimental"))
table = [[active["derived_responders"], active["n"] - active["derived_responders"]],
         [placebo["derived_responders"], placebo["n"] - placebo["derived_responders"]]]
odds_ratio, pvalue = fisher_exact(table, alternative="two-sided")
result["NCT03548220_hb_response"] = {
    "timeframe": hb_response.get("timeFrame"),
    "groups": response_rows,
    "fisher_table_active_vs_placebo_rows_response_no_response": table,
    "odds_ratio": float(odds_ratio) if __import__("math").isfinite(float(odds_ratio)) else None,
    "fisher_pvalue": float(pvalue),
    "risk_difference": active["percent"] / 100 - placebo["percent"] / 100,
}

hb_change = next(o for o in outcomes if o["title"].startswith("Average Change From Baseline in Hb Concentration at Weeks 16, 20 and 24"))
hb_values = measurements(hb_change)
hb_groups = group_map(hb_change)
change_rows = []
for group_id, title in hb_groups.items():
    change_rows.append({"group": title, "n": denominator(hb_change, group_id),
                       "ls_mean_change_g_L": hb_values[group_id]["value"],
                       "spread_as_posted": hb_values[group_id]["spread"],
                       "dispersion_type": hb_change.get("dispersionType")})
active_change = next(x for x in change_rows if x["group"].startswith("Experimental"))
placebo_change = next(x for x in change_rows if x["group"].startswith("Placebo"))
result["NCT03548220_hb_change"] = {
    "timeframe": hb_change.get("timeFrame"),
    "groups": change_rows,
    "difference_active_minus_placebo_g_L": active_change["ls_mean_change_g_L"] - placebo_change["ls_mean_change_g_L"],
}

atp_outcomes = load("NCT02476916")
atp_rows = []
for outcome in atp_outcomes:
    title = outcome["title"]
    if title.startswith(("Maximum Change From Baseline Response Value", "BRmax")) and (
        "ATP" in title or "Adenosine Triphosphate" in title
    ):
        groups = group_map(outcome)
        values = measurements(outcome)
        for group_id, title in groups.items():
            atp_rows.append({
                "title": outcome["title"],
                "timeframe": outcome.get("timeFrame"),
                "group": title,
                "n": denominator(outcome, group_id),
                "mean_change_ug_mL": values[group_id]["value"],
                "sd_ug_mL": values[group_id]["spread"],
            })
result["NCT02476916_ATP"] = atp_rows

with (OUT / "clinical_summary.json").open("w") as handle:
    json.dump(result, handle, indent=2)
print(json.dumps(result, indent=2))
