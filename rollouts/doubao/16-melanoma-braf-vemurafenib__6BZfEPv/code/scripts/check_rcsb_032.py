#!/usr/bin/env python3
"""Resolve all public PDB entries containing nonpolymer component 032."""

import json
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis" / "tables"
RAW = ROOT / "data" / "raw" / "structures"


def get_json(url: str) -> dict:
    response = requests.get(url, timeout=60)
    response.raise_for_status()
    return response.json()


def main() -> None:
    query = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
                "operator": "exact_match",
                "value": "032",
            },
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 1000}},
    }
    response = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=query, timeout=60)
    response.raise_for_status()
    search = response.json()
    (RAW / "rcsb_032_entries.json").write_text(json.dumps(search, indent=2) + "\n")

    records = []
    identifiers = [item["identifier"] for item in search["result_set"]]
    for entry_id in identifiers:
        entry = get_json(f"https://data.rcsb.org/rest/v1/core/entry/{entry_id}")
        entity_ids = entry["rcsb_entry_container_identifiers"]["polymer_entity_ids"]
        entities = []
        for entity_id in entity_ids:
            entity = get_json(
                f"https://data.rcsb.org/rest/v1/core/polymer_entity/{entry_id}/{entity_id}"
            )
            container = entity.get("rcsb_polymer_entity_container_identifiers", {})
            entities.append(
                {
                    "entity_id": entity_id,
                    "description": entity.get("rcsb_polymer_entity", {}).get("pdbx_description"),
                    "mutations": entity.get("rcsb_polymer_entity", {}).get("pdbx_mutation"),
                    "uniprot": [
                        ref.get("database_accession")
                        for ref in container.get("reference_sequence_identifiers", [])
                        if ref.get("database_name") == "UniProt"
                    ],
                }
            )
        records.append(
            {
                "entry": entry_id,
                "title": entry.get("struct", {}).get("title"),
                "resolution_A": entry.get("rcsb_entry_info", {}).get("resolution_combined"),
                "polymer_entities": entities,
            }
        )

    result = {"query_total": search["total_count"], "entries": records}
    (OUT / "rcsb_032_targets.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
