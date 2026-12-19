import concurrent.futures
import sys
import time
from pathlib import Path

import pandas as pd
import requests


def fetch(url, destination):
    if destination.exists() and destination.stat().st_size > 10000:
        return destination.name, "cached", destination.stat().st_size
    last_error = None
    for attempt in range(8):
        try:
            response = requests.get(url, timeout=(20, 120))
            if response.status_code == 200 and len(response.content) > 10000:
                destination.write_bytes(response.content)
                return destination.name, "downloaded", len(response.content)
            last_error = f"HTTP {response.status_code}, {len(response.content)} bytes"
        except requests.RequestException as exc:
            last_error = str(exc)
        time.sleep(min(2 ** attempt, 20))
    return destination.name, f"FAILED: {last_error}", 0


def main():
    sdrf_path = Path(sys.argv[1])
    output_dir = Path(sys.argv[2])
    base_url = sys.argv[3].rstrip("/")
    output_dir.mkdir(parents=True, exist_ok=True)
    sdrf = pd.read_csv(sdrf_path, sep="\t", dtype=str)
    names = sorted(sdrf["Derived Array Data File"].dropna().unique())
    jobs = [(f"{base_url}/{name}", output_dir / name) for name in names]
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        futures = [pool.submit(fetch, url, path) for url, path in jobs]
        for index, future in enumerate(concurrent.futures.as_completed(futures), 1):
            result = future.result()
            results.append(result)
            if index % 25 == 0 or result[1].startswith("FAILED"):
                print(f"{index}/{len(jobs)} {result}", flush=True)
    report = pd.DataFrame(results, columns=["file", "status", "bytes"])
    report.to_csv(output_dir / "download_report.tsv", sep="\t", index=False)
    print(report["status"].str.split(":").str[0].value_counts().to_string())
    if report["status"].str.startswith("FAILED").any():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
