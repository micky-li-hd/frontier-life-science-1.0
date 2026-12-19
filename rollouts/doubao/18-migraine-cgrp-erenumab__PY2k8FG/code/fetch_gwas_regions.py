import json
import time
from pathlib import Path

import pysam


ROOT = Path("/app")
OUT = ROOT / "data/raw/gwas/regions"
OUT.mkdir(parents=True, exist_ok=True)

DATASETS = {
    "GCST90000016": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000016/harmonised/GCST90000016.h.tsv.gz",
    "GCST90468142": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90468001-GCST90469000/GCST90468142/harmonised/GCST90468142.h.tsv.gz",
}

GENES = ["CALCA", "CALCB", "CALCRL", "RAMP1", "CALCR"]


def fetch_with_retry(tabix_file, chrom, start, end, attempts=4):
    last_error = None
    for attempt in range(attempts):
        try:
            return list(tabix_file.fetch(str(chrom), max(0, start - 1), end))
        except Exception as exc:
            last_error = exc
            time.sleep(2 ** attempt)
    raise last_error


def main():
    manifest = []
    coords = {}
    for gene in GENES:
        path = ROOT / f"data/raw/reference/ensembl_{gene}_GRCh38.json"
        data = json.loads(path.read_text())
        coords[gene] = {
            "chrom": int(data["seq_region_name"]),
            "start": int(data["start"]),
            "end": int(data["end"]),
            "strand": int(data["strand"]),
            "ensembl_id": data["id"],
        }

    for dataset, url in DATASETS.items():
        tabix_file = pysam.TabixFile(url)
        for gene in GENES:
            locus = coords[gene]
            start = max(1, locus["start"] - 1_000_000)
            end = locus["end"] + 1_000_000
            rows = fetch_with_retry(tabix_file, locus["chrom"], start, end)
            destination = OUT / f"{dataset}_{gene}_plus1Mb.tsv"
            destination.write_text("\n".join(rows) + ("\n" if rows else ""))
            manifest.append({
                "dataset": dataset,
                "source_url": url,
                "gene": gene,
                "chrom": locus["chrom"],
                "query_start_1based": start,
                "query_end_1based": end,
                "n_rows": len(rows),
                "file": str(destination.relative_to(ROOT)),
            })
            print(dataset, gene, f"{locus['chrom']}:{start}-{end}", len(rows), flush=True)
        tabix_file.close()

    (OUT / "manifest.json").write_text(json.dumps({
        "genome_build": "GRCh38",
        "coordinate_system": "1-based inclusive query bounds",
        "column_map": {
            "chromosome": 0,
            "base_pair_location_GRCh38": 1,
            "allele_1": 2,
            "allele_2": 3,
            "column_5": 4,
            "column_6": 5,
            "column_7": 6,
            "p_value": 7,
            "remainder": "dataset-specific identifiers and harmonization metadata",
        },
        "gene_coordinates": coords,
        "queries": manifest,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
