#!/usr/bin/env python3
"""Download the current ClinVar submission summary in independent byte ranges."""

import concurrent.futures
import sys
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/submission_summary.txt.gz"
OUT = ROOT / "data" / "raw" / "clinvar_submission_summary.txt.gz"
PARTS = ROOT / "data" / "raw" / "clinvar_submission_parts"
N_WORKERS = 8


def remote_size():
    for attempt in range(8):
        try:
            response = requests.head(URL, timeout=60, allow_redirects=True)
            response.raise_for_status()
            return int(response.headers["Content-Length"])
        except Exception:
            if attempt == 7:
                raise
            time.sleep(2)


def fetch_range(index, start, end):
    PARTS.mkdir(parents=True, exist_ok=True)
    path = PARTS / f"part_{index:03d}"
    expected = end - start + 1
    if path.exists() and path.stat().st_size == expected:
        return index, expected
    for attempt in range(10):
        try:
            response = requests.get(
                URL,
                headers={"Range": f"bytes={start}-{end}", "User-Agent": "PKLR-evidence-analysis/1.0"},
                timeout=(30, 300),
            )
            if response.status_code != 206 or len(response.content) != expected:
                raise RuntimeError(f"HTTP {response.status_code}, {len(response.content)} bytes")
            path.write_bytes(response.content)
            return index, expected
        except Exception as exc:
            if attempt == 9:
                raise
            print(f"part {index}, attempt {attempt + 1}: {type(exc).__name__}", flush=True)
            time.sleep(min(2 ** attempt, 20))


def main():
    size = remote_size()
    chunk = (size + N_WORKERS - 1) // N_WORKERS
    ranges = []
    for index in range(N_WORKERS):
        start = index * chunk
        end = min(size - 1, (index + 1) * chunk - 1)
        if start <= end:
            ranges.append((index, start, end))
    with concurrent.futures.ThreadPoolExecutor(max_workers=N_WORKERS) as pool:
        futures = [pool.submit(fetch_range, *item) for item in ranges]
        for future in concurrent.futures.as_completed(futures):
            index, length = future.result()
            print(f"finished part {index}: {length} bytes", flush=True)
    with OUT.open("wb") as output:
        for index, _, _ in ranges:
            output.write((PARTS / f"part_{index:03d}").read_bytes())
    if OUT.stat().st_size != size:
        raise RuntimeError(f"assembled size {OUT.stat().st_size} != {size}")
    print(f"assembled {OUT} ({size} bytes)")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
