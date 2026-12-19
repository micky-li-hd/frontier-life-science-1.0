#!/usr/bin/env python3
"""Annotate ClinVar alleles against the canonical PKLR transcript with Ensembl VEP."""

import csv
import json
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
ROWS = list(csv.DictReader((ROOT / "data/processed/clinvar_pklr_joined.tsv").open(), delimiter="\t"))
URL = "https://rest.ensembl.org/vep/human/region"
out_path = ROOT / "data/raw/vep_PKLR_all.json"

all_results = []
for start in range(0, len(ROWS), 100):
    batch = ROWS[start:start + 100]
    payload = {
        "variants": [
            f"{r['chrom']} {r['pos']} {r['vcf_id'] or '.'} {r['ref']} {r['alt']} . . ."
            for r in batch
        ]
    }
    for attempt in range(8):
        try:
            response = requests.post(
                URL,
                headers={"Content-Type": "application/json", "Accept": "application/json"},
                json=payload,
                timeout=180,
            )
            if response.status_code != 200:
                raise RuntimeError(f"HTTP {response.status_code}: {response.text[:300]}")
            results = response.json()
            all_results.extend(results)
            print(f"batch {start}-{start + len(batch) - 1}: {len(results)} results", flush=True)
            break
        except Exception as exc:
            if attempt == 7:
                raise
            print(f"batch at {start}, attempt {attempt + 1}: {type(exc).__name__}", flush=True)
            time.sleep(min(2 ** attempt, 20))
    time.sleep(0.25)

out_path.write_text(json.dumps(all_results))
print(f"wrote {len(all_results)} records to {out_path}")
