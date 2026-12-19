#!/usr/bin/env python3
"""Download a URL in verified byte ranges using curl subprocesses."""
import argparse
import concurrent.futures
import os
import subprocess
import time


def remote_size(url):
    for attempt in range(8):
        result = subprocess.run(
            ["curl", "-4", "-L", "-sSI", "--http1.1", "--connect-timeout", "30",
             "--max-time", "90", url],
            capture_output=True, text=True,
        )
        lengths = [line for line in result.stdout.splitlines()
                   if line.lower().startswith("content-length:")]
        if result.returncode == 0 and lengths:
            return int(lengths[-1].split(":", 1)[1].strip())
        print(f"HEAD attempt {attempt + 1} failed: {result.stderr[-300:]}", flush=True)
        time.sleep(2)
    raise RuntimeError("Could not determine remote size")


def fetch_range(task):
    url, path, start, end, expected = task
    if os.path.exists(path) and os.path.getsize(path) == expected:
        return start, expected, True
    tmp = path + ".tmp"
    for attempt in range(10):
        try:
            if os.path.exists(tmp):
                os.remove(tmp)
            result = subprocess.run(
                ["curl", "-4", "-L", "-sS", "--http1.1", "--fail",
                 "--retry", "4", "--retry-all-errors", "--retry-delay", "2",
                 "--connect-timeout", "30", "--max-time", "900",
                 "-r", f"{start}-{end}", "-o", tmp, url],
                capture_output=True, text=True,
            )
            size = os.path.getsize(tmp) if os.path.exists(tmp) else -1
            if result.returncode == 0 and size == expected:
                os.replace(tmp, path)
                return start, size, False
            print(f"range {start}-{end} attempt {attempt + 1}: rc={result.returncode} "
                  f"size={size}/{expected} {result.stderr[-200:]}", flush=True)
        except Exception as exc:
            print(f"range {start}-{end} attempt {attempt + 1}: {exc}", flush=True)
        time.sleep(min(2 ** attempt, 20))
    raise RuntimeError(f"Failed range {start}-{end}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("url")
    parser.add_argument("output")
    parser.add_argument("--chunk", type=int, default=4 * 1024 * 1024)
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()

    size = remote_size(args.url)
    print(f"remote size {size}", flush=True)
    part_dir = args.output + ".parts"
    os.makedirs(part_dir, exist_ok=True)
    tasks = []
    for index, start in enumerate(range(0, size, args.chunk)):
        end = min(size - 1, start + args.chunk - 1)
        tasks.append((args.url, os.path.join(part_dir, f"{index:06d}"),
                      start, end, end - start + 1))
    completed = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(fetch_range, task) for task in tasks]
        for future in concurrent.futures.as_completed(futures):
            future.result()
            completed += 1
            if completed % 5 == 0 or completed == len(tasks):
                print(f"completed {completed}/{len(tasks)} ranges", flush=True)
    with open(args.output, "wb") as out:
        for task in tasks:
            with open(task[1], "rb") as part:
                while True:
                    block = part.read(8 * 1024 * 1024)
                    if not block:
                        break
                    out.write(block)
    actual = os.path.getsize(args.output)
    if actual != size:
        raise RuntimeError(f"Assembled size {actual} != {size}")
    print(f"assembled {args.output} {actual} bytes", flush=True)


if __name__ == "__main__":
    main()
