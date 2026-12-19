#!/usr/bin/env python3
"""Stream the GRCh38 ClinVar VCF and retain the PKLR locus +/-10 kb."""

import argparse
import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "data/raw/clinvar_GRCh38.vcf.gz"
DEFAULT_OUTPUT = ROOT / "data/raw/clinvar_PKLR_region.vcf"
CHROM = "1"
START = 155279265
END = 155311443


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    n_region = 0
    with gzip.open(args.input, "rt", encoding="utf-8") as source, args.output.open("w") as target:
        for line in source:
            if line.startswith("#"):
                target.write(line)
                continue
            fields = line.split("\t", 3)
            if fields[0] == CHROM and START <= int(fields[1]) <= END:
                target.write(line)
                n_region += 1
    print(f"wrote {n_region} region records to {args.output}")


if __name__ == "__main__":
    main()
