import json
import sys
import time
from pathlib import Path

import pysam

ROOT = Path("/app")
OUT = ROOT / "data/raw/gwas/regions"
URL = "https://storage.googleapis.com/finngen-public-data-r11/summary_stats/finngen_R11_G6_MIGRAINE.gz"
INDEX = str(ROOT / "data/raw/gwas/finngen_R11_G6_MIGRAINE.gz.tbi")
manifest = json.loads((OUT / "manifest.json").read_text())
coords = manifest["gene_coordinates"]
genes = sys.argv[1:] or list(coords)
queries = []
for gene in genes:
    locus = coords[gene]
    start = max(1, locus["start"] - 1_000_000)
    end = locus["end"] + 1_000_000
    last_error = None
    for attempt in range(6):
        try:
            tabix = pysam.TabixFile(URL, index=INDEX)
            rows = list(tabix.fetch(str(locus["chrom"]), start - 1, end))
            tabix.close()
            break
        except Exception as exc:
            last_error = exc
            print("retry", gene, attempt + 1, str(exc), flush=True)
            time.sleep(3 * (attempt + 1))
    else:
        raise last_error
    path = OUT / f"FinnGen_R11_G6_MIGRAINE_{gene}_plus1Mb.tsv"
    path.write_text("\n".join(rows) + ("\n" if rows else ""))
    queries.append({"dataset": "FinnGen_R11_G6_MIGRAINE", "gene": gene, "chrom": locus["chrom"], "start": start, "end": end, "n_rows": len(rows), "file": str(path.relative_to(ROOT))})
    print(gene, len(rows), flush=True)
(OUT / f"finngen_manifest_{'_'.join(genes)}.json").write_text(json.dumps({"source_url": URL, "index": INDEX, "queries": queries}, indent=2) + "\n")
