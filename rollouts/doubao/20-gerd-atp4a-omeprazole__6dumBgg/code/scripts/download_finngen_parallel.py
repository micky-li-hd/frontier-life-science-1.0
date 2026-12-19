import concurrent.futures
import os
import sys
import time
import requests
import pandas as pd

PHENOTYPES = sys.argv[1:] or ["K11_REFLUX", "K11_GASTRODUOULC"]
CHUNK = 32 * 1024 * 1024
WORKERS = 12
manifest = pd.read_csv("data/finngen_r12_manifest.tsv", sep="\t").set_index("phenocode")

def head_size(url):
    for attempt in range(6):
        try:
            response = requests.head(url, timeout=60, allow_redirects=True)
            response.raise_for_status()
            return int(response.headers["Content-Length"])
        except Exception as exc:
            print("HEAD retry", attempt + 1, type(exc).__name__, flush=True)
            time.sleep(2 + attempt)
    raise RuntimeError("HEAD failed")

def download_chunk(url, path, start, end, size):
    expected = end - start + 1
    for attempt in range(8):
        try:
            with requests.get(url, headers={"Range": f"bytes={start}-{end}"}, stream=True, timeout=(30, 180)) as response:
                if response.status_code != 206:
                    raise RuntimeError(f"expected 206, got {response.status_code}")
                data = response.content
            if len(data) != expected:
                raise RuntimeError(f"short chunk {len(data)} != {expected}")
            with open(path, "r+b") as handle:
                handle.seek(start)
                handle.write(data)
            return start, len(data)
        except Exception as exc:
            print("chunk retry", start, attempt + 1, type(exc).__name__, str(exc)[:100], flush=True)
            time.sleep(2 + attempt)
    raise RuntimeError(f"chunk failed {start}-{end}")

for phenotype in PHENOTYPES:
    url = manifest.loc[phenotype, "path_https"]
    path = f"data/finngen_R12_{phenotype}.gz"
    size = head_size(url)
    print(phenotype, "size", size, flush=True)
    if not os.path.exists(path) or os.path.getsize(path) != size:
        with open(path, "wb") as handle:
            handle.truncate(size)
    jobs = [(i, min(i + CHUNK - 1, size - 1)) for i in range(0, size, CHUNK)]
    done_bytes = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as executor:
        futures = [executor.submit(download_chunk, url, path, start, end, size) for start, end in jobs]
        for future in concurrent.futures.as_completed(futures):
            start, length = future.result()
            done_bytes += length
            print(phenotype, f"{done_bytes / size:.1%}", "chunk", start, flush=True)
    print("downloaded", path, os.path.getsize(path), flush=True)
