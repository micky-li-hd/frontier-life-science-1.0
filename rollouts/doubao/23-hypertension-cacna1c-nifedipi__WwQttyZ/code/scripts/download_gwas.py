#!/usr/bin/env python3
"""Download the EBI GWAS SBP summary file in independently retried ranges."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import time

import requests

URL = ("http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
       "GCST006001-GCST007000/GCST006624/Evangelou_30224653_SBP.txt.gz")
SIZE = 136_130_586
CHUNK = 2_000_000
OUT = Path("data/raw/gwas/Evangelou_30224653_SBP.txt.gz")
PARTS = Path("data/raw/gwas/parts")
PARTS.mkdir(parents=True, exist_ok=True)


def fetch(start):
    end = min(SIZE - 1, start + CHUNK - 1)
    expected = end - start + 1
    part = PARTS / f"{start:012d}-{end:012d}"
    if part.exists() and part.stat().st_size == expected:
        return start, expected
    last_error = None
    for attempt in range(8):
        try:
            response = requests.get(URL, headers={"Range": f"bytes={start}-{end}"}, timeout=(20, 120))
            if response.status_code != 206:
                raise RuntimeError(f"HTTP {response.status_code}, expected 206")
            data = response.content
            if len(data) != expected:
                raise RuntimeError(f"got {len(data)} bytes, expected {expected}")
            temporary = part.with_suffix(".tmp")
            temporary.write_bytes(data)
            temporary.replace(part)
            print(f"{start}-{end} OK", flush=True)
            return start, expected
        except Exception as exc:
            last_error = exc
            time.sleep(min(10, 1.5 * (attempt + 1)))
    raise RuntimeError(f"range {start}-{end} failed: {last_error}")


starts = list(range(0, SIZE, CHUNK))
with ThreadPoolExecutor(max_workers=8) as pool:
    futures = [pool.submit(fetch, start) for start in starts]
    for future in as_completed(futures):
        future.result()

with OUT.open("wb") as merged:
    for start in starts:
        end = min(SIZE - 1, start + CHUNK - 1)
        merged.write((PARTS / f"{start:012d}-{end:012d}").read_bytes())
if OUT.stat().st_size != SIZE:
    raise RuntimeError("merged size mismatch")
print(f"merged {OUT} ({SIZE} bytes)", flush=True)
