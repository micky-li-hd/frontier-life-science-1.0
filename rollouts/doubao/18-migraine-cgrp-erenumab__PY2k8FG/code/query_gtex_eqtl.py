import csv
import json
import sys
import time
from pathlib import Path

import pysam

ROOT = Path("/app")
OUT = ROOT / "data/raw/eqtl"
OUT.mkdir(parents=True, exist_ok=True)
BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015"
GENES = {
    "ENSG00000110680": "CALCA",
    "ENSG00000175868": "CALCB",
    "ENSG00000064989": "CALCRL",
    "ENSG00000132329": "RAMP1",
    "ENSG00000004948": "CALCR",
}
INTERVALS = [
    ("11", 13_900_000, 16_100_000),
    ("2", 186_300_000, 188_500_000),
    ("2", 236_800_000, 239_000_000),
]
HEADER = [
    "molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
    "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
    "molecular_trait_object_id", "gene_id", "median_tpm", "rsid",
]


def main(dataset):
    url = f"{BASE}/{dataset}/{dataset}.all.tsv.gz"
    target_path = OUT / f"{dataset}_cgrp_rows.tsv"
    summary_path = OUT / f"{dataset}_summary.json"
    tabix = pysam.TabixFile(url)
    total = 0
    target_count = 0
    minima = {}
    with target_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(HEADER)
        for chrom, start, end in INTERVALS:
            for attempt in range(4):
                try:
                    iterator = tabix.fetch(chrom, start - 1, end)
                    break
                except Exception:
                    if attempt == 3:
                        raise
                    time.sleep(2 ** attempt)
            for row in iterator:
                fields = row.split("\t")
                total += 1
                gene_id = fields[16]
                if gene_id not in GENES:
                    continue
                writer.writerow(fields)
                target_count += 1
                gene = GENES[gene_id]
                pvalue = float(fields[8])
                if gene not in minima or pvalue < minima[gene]["pvalue"]:
                    minima[gene] = {
                        "pvalue": pvalue,
                        "variant": fields[5],
                        "rsid": fields[18],
                        "position": int(fields[2]),
                        "beta": float(fields[9]),
                        "se": float(fields[10]),
                        "median_tpm": fields[17],
                    }
                if target_count % 10000 == 0:
                    print(dataset, "target rows", target_count, "scanned", total, flush=True)
    tabix.close()
    summary = {"dataset": dataset, "url": url, "rows_scanned": total, "target_rows": target_count, "minima": minima}
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main(sys.argv[1])
