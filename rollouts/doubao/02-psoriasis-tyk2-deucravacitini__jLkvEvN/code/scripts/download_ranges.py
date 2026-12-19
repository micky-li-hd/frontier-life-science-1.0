#!/usr/bin/env python3
import concurrent.futures
import hashlib
import subprocess
import sys
from pathlib import Path


def head_size(url):
    result = subprocess.run(
        ["curl", "-4", "-sSIL", "--max-time", "60", url],
        check=True, capture_output=True, text=True,
    )
    lengths = [
        int(line.split(":", 1)[1].strip())
        for line in result.stdout.splitlines()
        if line.lower().startswith("content-length:")
    ]
    return lengths[-1]


def fetch_range(args):
    url, start, end, part = args
    expected = end - start + 1
    if part.exists() and part.stat().st_size == expected:
        return part
    for attempt in range(6):
        tmp = part.with_suffix(part.suffix + ".tmp")
        result = subprocess.run([
            "curl", "-4", "-L", "--fail", "--max-time", "300",
            "--retry", "2", "--retry-all-errors", "-sS",
            "-r", f"{start}-{end}", url, "-o", str(tmp),
        ], capture_output=True, text=True)
        if result.returncode == 0 and tmp.exists() and tmp.stat().st_size == expected:
            tmp.replace(part)
            print(f"finished {start}-{end}", flush=True)
            return part
        print(f"retry {attempt + 1} for {start}-{end}: {result.stderr[-300:]}", flush=True)
    raise RuntimeError(f"failed range {start}-{end}")


def main():
    url = sys.argv[1]
    output = Path(sys.argv[2])
    expected_md5 = sys.argv[3] if len(sys.argv) > 3 else None
    chunk_size = 8 * 1024 * 1024
    size = head_size(url)
    print(f"size={size}", flush=True)
    parts_dir = output.with_suffix(output.suffix + ".parts")
    parts_dir.mkdir(exist_ok=True)
    jobs = []
    for index, start in enumerate(range(0, size, chunk_size)):
        end = min(size - 1, start + chunk_size - 1)
        jobs.append((url, start, end, parts_dir / f"part_{index:04d}"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(fetch_range, jobs))
    with output.open("wb") as out:
        for _, start, end, part in jobs:
            with part.open("rb") as handle:
                while True:
                    block = handle.read(1024 * 1024)
                    if not block:
                        break
                    out.write(block)
    actual_size = output.stat().st_size
    assert actual_size == size, (actual_size, size)
    if expected_md5:
        with output.open("rb") as handle:
            digest = hashlib.file_digest(handle, "md5").hexdigest()
        print(f"md5={digest}")
        assert digest == expected_md5, (digest, expected_md5)
    print(f"wrote {output} ({actual_size} bytes)", flush=True)


if __name__ == "__main__":
    main()
