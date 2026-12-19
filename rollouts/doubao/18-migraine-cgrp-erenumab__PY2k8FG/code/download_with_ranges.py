import concurrent.futures
import hashlib
import sys
import time
from pathlib import Path

import requests

URL = sys.argv[1]
DEST = Path(sys.argv[2])
EXPECTED_MD5 = sys.argv[3] if len(sys.argv) > 3 else None
WORKERS = int(sys.argv[4]) if len(sys.argv) > 4 else 8

head = requests.head(URL, allow_redirects=True, timeout=60)
head.raise_for_status()
size = int(head.headers["Content-Length"])
chunk_size = (size + WORKERS - 1) // WORKERS
ranges = []
for index in range(WORKERS):
    start = index * chunk_size
    end = min(size - 1, (index + 1) * chunk_size - 1)
    if start <= end:
        ranges.append((index, start, end))
parts_dir = DEST.with_suffix(DEST.suffix + ".parts")
parts_dir.mkdir(parents=True, exist_ok=True)


def download(item):
    index, start, end = item
    part = parts_dir / f"part_{index:03d}"
    expected = end - start + 1
    if part.exists() and part.stat().st_size == expected:
        return index, expected
    for attempt in range(6):
        try:
            with requests.get(URL, headers={"Range": f"bytes={start}-{end}"}, stream=True, timeout=(30, 180)) as response:
                if response.status_code != 206:
                    raise RuntimeError(f"status {response.status_code}")
                with part.open("wb") as handle:
                    for chunk in response.iter_content(1024 * 1024):
                        if chunk:
                            handle.write(chunk)
            if part.stat().st_size != expected:
                raise RuntimeError(f"short part {part.stat().st_size} != {expected}")
            print("finished", index, expected, flush=True)
            return index, expected
        except Exception as exc:
            print("retry", index, attempt + 1, str(exc), flush=True)
            time.sleep(2 ** attempt)
    raise RuntimeError(f"failed part {index}")


with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as executor:
    list(executor.map(download, ranges))

with DEST.open("wb") as output:
    for index, _, _ in ranges:
        part = parts_dir / f"part_{index:03d}"
        with part.open("rb") as handle:
            while True:
                block = handle.read(8 * 1024 * 1024)
                if not block:
                    break
                output.write(block)

if DEST.stat().st_size != size:
    raise RuntimeError(f"wrong final size {DEST.stat().st_size} != {size}")
if EXPECTED_MD5:
    digest = hashlib.md5()
    with DEST.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != EXPECTED_MD5:
        raise RuntimeError(f"md5 mismatch {digest.hexdigest()} != {EXPECTED_MD5}")
    print("md5", digest.hexdigest(), flush=True)
print("done", DEST, size, flush=True)
