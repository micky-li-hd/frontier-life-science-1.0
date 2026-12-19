#!/usr/bin/env python3
import argparse
import gzip


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--chrom", default="17")
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--end", type=int, required=True)
    args = parser.parse_args()
    n_total = n_region = 0
    with gzip.open(args.input, "rt") as src, open(args.output, "w") as dst:
        header = src.readline()
        dst.write(header)
        for line in src:
            n_total += 1
            fields = line.split("\t", 3)
            if len(fields) < 2:
                continue
            chrom = fields[0].removeprefix("chr")
            if chrom != args.chrom:
                continue
            try:
                pos = int(fields[1])
            except ValueError:
                continue
            if args.start <= pos <= args.end:
                dst.write(line)
                n_region += 1
    print(f"scanned {n_total} rows; wrote {n_region} rows to {args.output}")


if __name__ == "__main__":
    main()
