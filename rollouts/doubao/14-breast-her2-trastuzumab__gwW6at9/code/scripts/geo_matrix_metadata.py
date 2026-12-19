#!/usr/bin/env python3
"""Read only sample metadata from a GEO series-matrix header."""
import csv
import gzip
import io
import sys
from pathlib import Path

import requests


def fetch_header(gse: str) -> list[list[str]]:
    prefix = gse[:-3] + "nnn"
    url = (
        f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/"
        f"{gse}_series_matrix.txt.gz"
    )
    response = requests.get(url, stream=True, timeout=180)
    response.raise_for_status()
    rows = []
    with gzip.GzipFile(fileobj=response.raw) as handle:
        text = io.TextIOWrapper(handle, encoding="utf-8", errors="replace")
        for line in text:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                rows.append(next(csv.reader([line], delimiter="\t")))
    response.close()
    return rows


def main(accessions: list[str]) -> None:
    outdir = Path("/app/data/geo")
    outdir.mkdir(parents=True, exist_ok=True)
    for gse in accessions:
        rows = fetch_header(gse)
        values = {}
        for row in rows:
            key = row[0]
            vals = row[1:]
            if key == "!Sample_geo_accession":
                values["accession"] = vals
            elif key == "!Sample_title":
                values["title"] = vals
            elif key == "!Sample_source_name_ch1":
                values["source"] = vals
            elif key in ("!Sample_characteristics_ch1", "!Sample_description"):
                for idx, value in enumerate(vals):
                    if ": " in value:
                        field, content = value.split(": ", 1)
                    else:
                        field, content = key.removeprefix("!Sample_"), value
                    column = field.strip().lower().replace(" ", "_")
                    values.setdefault(column, [""] * len(values.get("accession", vals)))
                    if idx >= len(values[column]):
                        values[column].extend([""] * (idx + 1 - len(values[column])))
                    values[column][idx] = content.strip()
        n = len(values.get("accession", []))
        columns = list(values)
        path = outdir / f"{gse}_metadata.tsv"
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(columns)
            for i in range(n):
                writer.writerow([values[c][i] if i < len(values[c]) else "" for c in columns])
        print(f"{gse}: {n} samples, {len(columns)} fields -> {path}")
        for col in columns:
            if col not in ("accession", "title"):
                uniq = sorted(set(values[col]))
                shown = "; ".join(uniq[:8])
                if len(uniq) > 8:
                    shown += f"; ... ({len(uniq)} levels)"
                print(f"  {col}: {shown[:600]}")


if __name__ == "__main__":
    main(sys.argv[1:])
