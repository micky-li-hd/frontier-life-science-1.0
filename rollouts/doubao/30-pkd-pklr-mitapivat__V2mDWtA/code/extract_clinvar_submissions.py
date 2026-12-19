#!/usr/bin/env python3
"""Extract PKLR-related SCV rows from the full ClinVar submission summary.

Selection mirrors the original query: VariationID returned by the PKLR ESearch,
or an SCV whose SubmittedGeneSymbol is exactly PKLR. All rows for a selected
VariationID are retained, including '-' and multigene symbol values.
"""

import argparse
import csv
import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
DEFAULT_INPUT = RAW / "clinvar_submission_summary_full.gz"
DEFAULT_OUTPUT = RAW / "clinvar_PKLR_submissions.tsv"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--ids", type=Path, default=RAW / "clinvar_PKLR_ids.txt")
    args = parser.parse_args()
    selected_ids = set(args.ids.read_text().split())
    header = None
    selected = []
    total = 0
    with gzip.open(args.input, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if not row:
                continue
            if row[0].startswith("#VariationID"):
                header = [row[0].lstrip("#")] + row[1:]
                continue
            if row[0].startswith("#"):
                continue
            total += 1
            if row[0] in selected_ids or (len(row) > 11 and row[11] == "PKLR"):
                selected.append(row)
    if header is None:
        raise RuntimeError("header not found")
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(selected)
    print(f"total submission rows={total} selected={len(selected)} columns={len(header)}")


if __name__ == "__main__":
    main()
