#!/usr/bin/env python3
import argparse
import concurrent.futures
import os
import sys
import time
import requests


def remote_size(url):
    response = requests.get(url, headers={"Range": "bytes=0-0"}, timeout=60)
    response.raise_for_status()
    content_range = response.headers.get("Content-Range", "")
    if "/" not in content_range:
        raise RuntimeError(f"Server does not provide byte ranges: {dict(response.headers)}")
    return int(content_range.rsplit("/", 1)[1])


def fetch_part(url, path, start, end, attempts=8):
    expected = end - start + 1
    if os.path.exists(path) and os.path.getsize(path) == expected:
        return path
    for attempt in range(1, attempts + 1):
        try:
            with requests.get(url, headers={"Range": f"bytes={start}-{end}"}, stream=True, timeout=(30, 120)) as response:
                response.raise_for_status()
                if response.status_code != 206:
                    raise RuntimeError(f"Expected 206, got {response.status_code}")
                tmp = path + ".tmp"
                remaining = expected
                with open(tmp, "wb") as handle:
                    for chunk in response.iter_content(1024 * 256):
                        if chunk:
                            if response.status_code == 206:
                                chunk = chunk[:remaining]
                            handle.write(chunk)
                            remaining -= len(chunk)
                            if remaining <= 0:
                                break
            if os.path.getsize(tmp) != expected:
                raise IOError(f"Got {os.path.getsize(tmp)} bytes, expected {expected}")
            os.replace(tmp, path)
            print(f"done {os.path.basename(path)} ({expected} bytes)", flush=True)
            return path
        except Exception as exc:
            print(f"retry {attempt} {os.path.basename(path)}: {exc}", flush=True)
            time.sleep(min(2 ** attempt, 20))
    raise RuntimeError(f"Failed part {path}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("url")
    parser.add_argument("output")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--chunk-mb", type=int, default=8)
    args = parser.parse_args()
    size = remote_size(args.url)
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    part_dir = args.output + ".parts"
    os.makedirs(part_dir, exist_ok=True)
    chunk_size = args.chunk_mb * 1024 * 1024
    ranges = []
    for index, start in enumerate(range(0, size, chunk_size)):
        end = min(start + chunk_size, size) - 1
        ranges.append((index, start, end))
    print(f"size={size} parts={len(ranges)}", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as pool:
        futures = [pool.submit(fetch_part, args.url, os.path.join(part_dir, f"part_{index:05d}"), start, end) for index, start, end in ranges]
        for future in concurrent.futures.as_completed(futures):
            future.result()
    if not os.path.exists(args.output) or os.path.getsize(args.output) != size:
        tmp_output = args.output + ".joining"
        with open(tmp_output, "wb") as output:
            for index, _, _ in ranges:
                part = os.path.join(part_dir, f"part_{index:05d}")
                with open(part, "rb") as handle:
                    while True:
                        block = handle.read(1024 * 1024)
                        if not block:
                            break
                        output.write(block)
        if os.path.getsize(tmp_output) != size:
            raise IOError("Joined file has wrong size")
        os.replace(tmp_output, args.output)
    print(f"complete {args.output} {size} bytes", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
