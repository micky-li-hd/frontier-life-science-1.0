#!/usr/bin/env python3
import concurrent.futures
import json
import os
import time

import requests


def fetch(row):
    variant = row["variantId"]
    tissue = row["tissueSiteDetailId"]
    safe = variant.replace(":", "_")
    path = f"/app/data/raw/gtex/dynamic/{tissue}__{safe}.json"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return row, path, "cached"
    params = {
        "gencodeId": "ENSG00000131473.16",
        "tissueSiteDetailId": tissue,
        "variantId": variant,
        "datasetId": "gtex_v8",
    }
    last = None
    for attempt in range(8):
        try:
            response = requests.get(
                "https://gtexportal.org/api/v2/association/dyneqtl",
                params=params, timeout=180,
            )
            if response.ok and response.text.startswith("{"):
                data = response.json()
                if "genotypes" in data and "error" in data:
                    with open(path, "w") as handle:
                        json.dump(data, handle)
                    return row, path, "fetched"
                last = f"missing fields: {response.text[:200]}"
            else:
                last = f"HTTP {response.status_code}: {response.text[:200]}"
        except Exception as exc:
            last = repr(exc)
        time.sleep(2 + attempt)
    raise RuntimeError(f"{tissue} {variant}: {last}")


def main():
    rows = json.load(open("/app/data/raw/gtex/acly_independentEqtl_all.json"))["data"]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(fetch, row) for row in rows]
        for future in concurrent.futures.as_completed(futures):
            row, path, status = future.result()
            print(status, row["tissueSiteDetailId"], row["variantId"], flush=True)


if __name__ == "__main__":
    main()
