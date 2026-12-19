#!/usr/bin/env python3
"""Retrieve ClinVar variation IDs returned by the PKLR gene-name search."""

import json
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"


def main():
    params = {"db": "clinvar", "term": "PKLR[Gene Name]", "retmax": 10000, "retmode": "json"}
    for attempt in range(10):
        try:
            response = requests.get(URL, params=params, timeout=(30, 120),
                                    headers={"User-Agent": "PKLR-evidence-analysis/1.0"})
            response.raise_for_status()
            result = response.json()["esearchresult"]
            break
        except Exception:
            if attempt == 9:
                raise
            time.sleep(min(2 ** attempt, 20))
    else:
        raise RuntimeError("unreachable")
    (RAW / "clinvar_PKLR_esearch.json").write_text(json.dumps(result))
    ids = result["idlist"]
    (RAW / "clinvar_PKLR_ids.txt").write_text("\n".join(ids) + "\n")
    print(f"ESearch count={result['count']} returned={len(ids)}")


if __name__ == "__main__":
    main()
