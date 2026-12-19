#!/usr/bin/env python3
"""Stream the first mates from an NCBI SRA FASTQ endpoint without downloading a whole run."""
import gzip
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[2]
run = sys.argv[1]
limit = int(sys.argv[2]) if len(sys.argv) > 2 else 50000
url = f"https://trace.ncbi.nlm.nih.gov/Traces/sra-reads-be/fastq?acc={run}"
out = ROOT / f"analysis/data/reads_prefix/{run}_{limit // 1000}k.fastq.gz"

with requests.get(url, stream=True, timeout=(30, 180)) as response:
    response.raise_for_status()
    response.raw.decode_content = False
    source = gzip.GzipFile(fileobj=response.raw)
    with gzip.open(out, "wt", compresslevel=1) as target:
        count = 0
        while count < limit:
            first = [source.readline() for _ in range(4)]
            if not first[0]:
                break
            if any(not line for line in first):
                raise RuntimeError("incomplete FASTQ record")
            # These plasmid runs are paired and NCBI interleaves the two mates.
            second = [source.readline() for _ in range(4)]
            if not second[0]:
                raise RuntimeError("expected paired second mate")
            target.writelines(line.decode() for line in first)
            count += 1
print(run, "first mates", count, out)
