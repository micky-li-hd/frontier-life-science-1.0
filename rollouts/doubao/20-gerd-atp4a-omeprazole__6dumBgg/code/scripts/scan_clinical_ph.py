import json
import time
import requests

base = "https://clinicaltrials.gov/api/v2/studies"
first = json.load(open("data/clinicaltrials/omeprazole_results_page1.json"))
studies = first["studies"]
token = first.get("nextPageToken")
params = {
    "query.intr": "omeprazole",
    "filter.advanced": "AREA[HasResults]true",
    "countTotal": "true",
    "pageSize": "100",
    "format": "json",
}
while token:
    params["pageToken"] = token
    for attempt in range(6):
        try:
            response = requests.get(base, params=params, timeout=180)
            response.raise_for_status()
            payload = response.json()
            break
        except Exception as exc:
            print("retry", attempt + 1, type(exc).__name__, str(exc)[:160])
            time.sleep(2 + attempt)
    else:
        raise RuntimeError("failed to retrieve remaining studies")
    studies.extend(payload["studies"])
    token = payload.get("nextPageToken")
    print("fetched", len(studies), "next", bool(token))
json.dump(studies, open("data/clinicaltrials/omeprazole_all_results.json", "w"))
rows = []
for study in studies:
    protocol = study["protocolSection"]
    identification = protocol["identificationModule"]
    nct = identification["nctId"]
    title = identification.get("briefTitle", "")
    arms = [a.get("label", "") for a in protocol.get("armsInterventionsModule", {}).get("armGroups", [])]
    for outcome in study.get("resultsSection", {}).get("outcomeMeasuresModule", {}).get("outcomeMeasures", []):
        text = (outcome.get("title", "") + " " + outcome.get("description", "")).lower()
        if any(term in text for term in ["gastric ph", "intragastric ph", "acid output", "gastric acid", "ph > 4", "ph>4"]):
            groups = {g["id"]: g["title"] for g in outcome.get("groups", [])}
            measurements = []
            for classification in outcome.get("classes", []):
                for category in classification.get("categories", []):
                    for measurement in category.get("measurements", []):
                        measurements.append({
                            "group": groups.get(measurement["groupId"], measurement["groupId"]),
                            "value": measurement.get("value"),
                            "spread": measurement.get("spread"),
                            "lowerLimit": measurement.get("lowerLimit"),
                            "upperLimit": measurement.get("upperLimit"),
                        })
            rows.append({
                "nct": nct,
                "title": title,
                "arms": arms,
                "outcome": outcome.get("title"),
                "description": outcome.get("description"),
                "param": outcome.get("paramType"),
                "dispersion": outcome.get("dispersionType"),
                "unit": outcome.get("unitOfMeasure"),
                "time": outcome.get("timeFrame"),
                "measurements": measurements,
            })
json.dump(rows, open("analysis/clinical_ph_outcomes.json", "w"), indent=2)
print("studies", len(studies), "matching outcomes", len(rows))
for row in rows:
    print("\n", row["nct"], "|", row["outcome"], "|", row["param"], row["unit"], "|", row["time"])
    print(" arms", row["arms"])
    print(" values", row["measurements"][:30])
