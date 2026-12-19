#!/usr/bin/env python3
"""Query gnomAD gnomad_r4 variants for PKLR and save the raw GraphQL response."""

import json
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/raw/gnomad_PKLR_variants_r4.json"
URL = "https://gnomad.broadinstitute.org/api"
QUERY = """query {
  gene(gene_symbol: "PKLR", reference_genome: GRCh38) {
    variants(dataset: gnomad_r4) {
      variant_id pos ref alt rsids
      exome { ac an af homozygote_count filters }
      genome { ac an af homozygote_count filters }
      transcript_consequence { major_consequence hgvsc hgvsp is_canonical lof lof_filter lof_flags }
    }
  }
}"""


def main():
    for attempt in range(8):
        try:
            response = requests.post(URL, json={"query": QUERY}, timeout=(30, 300),
                                     headers={"User-Agent": "PKLR-evidence-analysis/1.0"})
            response.raise_for_status()
            payload = response.json()
            if "errors" in payload:
                raise RuntimeError(json.dumps(payload["errors"])[:1000])
            variants = payload["data"]["gene"]["variants"]
            break
        except Exception:
            if attempt == 7:
                raise
            time.sleep(min(2 ** attempt, 20))
    OUT.write_text(json.dumps(payload))
    print(f"wrote {len(variants)} variants to {OUT}")


if __name__ == "__main__":
    main()
