#!/usr/bin/env python3
import json
from pathlib import Path

import pandas as pd


ROOT = Path("/app")
OUT = ROOT / "analysis/tables"
LOG = ROOT / "analysis/logs/ld_summary.log"


def main():
    instruments = pd.read_csv(OUT / "acly_eqtl_instruments.tsv", sep="\t")
    index_rsids = set(instruments.rsid)
    rows = []
    lines = []
    for rsid in ["rs62074954", "rs7219855"]:
        path = ROOT / f"data/raw/ld/{rsid}_ensembl_eur_ld.json"
        records = json.loads(path.read_text())
        lines.append(f"{rsid}: {len(records)} Ensembl EUR LD records returned")
        for record in records:
            other = record["variation2"]
            if other in index_rsids:
                rows.append({
                    "query_rsid": rsid,
                    "other_rsid": other,
                    "r2": float(record["r2"]),
                    "d_prime": float(record["d_prime"]),
                    "population": record["population_name"],
                })
        if rsid == "rs62074954":
            for record in sorted(records, key=lambda x: float(x["r2"]), reverse=True)[:10]:
                lines.append(f"  top proxy {record['variation2']} r2={float(record['r2']):.6g} D'={float(record['d_prime']):.6g}")
    ld = pd.DataFrame(rows).sort_values(["query_rsid", "r2"], ascending=[True, False])
    ld.to_csv(OUT / "ld_between_eqtl_index_variants.tsv", sep="\t", index=False)
    lines.append("\nLD between query and other eQTL index variants:")
    lines.append(ld.to_string(index=False, float_format=lambda x: f"{x:.6g}"))
    lines.append("Absence of a pair from the Ensembl response is not coded as r2=0; it may reflect query coverage or variant availability.")
    LOG.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
