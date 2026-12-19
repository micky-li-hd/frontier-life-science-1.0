#!/usr/bin/env python3
"""Assemble the downloaded byte ranges of submission_summary.txt.gz.

Part 1 (zero-based) was re-fetched as 13 consecutive chunks after the initial
range request failed. The output is byte-identical to the remote gzip if all
range files are complete.
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
PARTS = RAW / "clinvar_submission_parts"
MISSING = RAW / "clinvar_submission_missing"
OUT = RAW / "clinvar_submission_summary_full.gz"
EXPECTED_SIZE = 408986056


def main():
    with OUT.open("wb") as target:
        for index in (0, 1):
            target.write((PARTS / f"part_{index:03d}").read_bytes())
        for index in range(13):
            target.write((MISSING / f"chunk_{index:03d}").read_bytes())
        for index in range(3, 8):
            target.write((PARTS / f"part_{index:03d}").read_bytes())
    size = OUT.stat().st_size
    if size != EXPECTED_SIZE:
        raise RuntimeError(f"assembled size {size} != {EXPECTED_SIZE}")
    print(f"assembled {OUT} ({size} bytes)")


if __name__ == "__main__":
    main()
