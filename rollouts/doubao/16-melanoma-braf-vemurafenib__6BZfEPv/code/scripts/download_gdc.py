#!/usr/bin/env python3
"""Download open TCGA-SKCM GDC file metadata and selected raw files."""

import concurrent.futures
import hashlib
import json
import sys
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "gdc_skcm"
BASE = "https://api.gdc.cancer.gov"


def query_files(data_type: str, fields: str) -> dict:
    filters = {
        "op": "and",
        "content": [
            {
                "op": "=",
                "content": {"field": "cases.project.project_id", "value": "TCGA-SKCM"},
            },
            {"op": "=", "content": {"field": "data_type", "value": data_type}},
            {"op": "=", "content": {"field": "access", "value": "open"}},
        ],
    }
    response = requests.get(
        f"{BASE}/files",
        params={
            "filters": json.dumps(filters),
            "fields": fields,
            "format": "JSON",
            "size": "1000",
        },
        timeout=120,
    )
    response.raise_for_status()
    payload = response.json()
    total = payload["data"]["pagination"]["total"]
    if total != len(payload["data"]["hits"]):
        raise RuntimeError(f"Incomplete result: {len(payload['data']['hits'])} of {total}")
    return payload


def download_one(hit: dict, destination: Path) -> tuple[str, str]:
    file_id = hit["file_id"]
    output = destination / hit["file_name"]
    if output.exists() and output.stat().st_size == hit["file_size"]:
        digest = hashlib.sha256(output.read_bytes()).hexdigest()
        return file_id, digest
    temporary = output.with_suffix(output.suffix + ".tmp")
    for attempt in range(4):
        try:
            with requests.get(f"{BASE}/data/{file_id}", stream=True, timeout=180) as response:
                response.raise_for_status()
                with temporary.open("wb") as handle:
                    for chunk in response.iter_content(1024 * 1024):
                        if chunk:
                            handle.write(chunk)
            if temporary.stat().st_size != hit["file_size"]:
                raise RuntimeError(
                    f"Size mismatch for {file_id}: {temporary.stat().st_size} vs {hit['file_size']}"
                )
            temporary.replace(output)
            digest = hashlib.sha256(output.read_bytes()).hexdigest()
            return file_id, digest
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


def main() -> None:
    mode = sys.argv[1]
    if mode == "maf":
        fields = (
            "file_id,file_name,file_size,data_type,experimental_strategy,"
            "cases.case_id,cases.submitter_id"
        )
        payload = query_files("Masked Somatic Mutation", fields)
        (RAW / "maf_files.json").write_text(json.dumps(payload, indent=2) + "\n")
        hits = payload["data"]["hits"]
        destination = RAW / "maf"
    elif mode == "rna":
        fields = (
            "file_id,file_name,file_size,data_type,experimental_strategy,workflow_type,"
            "cases.case_id,cases.submitter_id,samples.sample_id,samples.submitter_id,"
            "samples.sample_type,portions.analytes.aliquots.aliquot_id"
        )
        payload = query_files("Gene Expression Quantification", fields)
        (RAW / "rna_files.json").write_text(json.dumps(payload, indent=2) + "\n")
        hits = payload["data"]["hits"]
        destination = RAW / "rna"
    elif mode == "rppa":
        fields = (
            "file_id,file_name,file_size,data_type,experimental_strategy,"
            "cases.case_id,cases.submitter_id"
        )
        payload = query_files("Protein Expression Quantification", fields)
        (RAW / "rppa_files.json").write_text(json.dumps(payload, indent=2) + "\n")
        hits = payload["data"]["hits"]
        destination = RAW / "rppa"
    else:
        raise SystemExit("mode must be maf, rna, or rppa")

    destination.mkdir(parents=True, exist_ok=True)
    print(f"{mode}: {len(hits)} files, {sum(h['file_size'] for h in hits)} bytes", flush=True)
    manifests = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        futures = [pool.submit(download_one, hit, destination) for hit in hits]
        for index, future in enumerate(concurrent.futures.as_completed(futures), 1):
            file_id, digest = future.result()
            manifests.append({"file_id": file_id, "sha256": digest})
            if index % 25 == 0 or index == len(hits):
                print(f"{mode}: completed {index}/{len(hits)}", flush=True)
    (RAW / f"{mode}_sha256.json").write_text(json.dumps(manifests, indent=2) + "\n")
    print(f"{mode}: DONE", flush=True)


if __name__ == "__main__":
    main()
