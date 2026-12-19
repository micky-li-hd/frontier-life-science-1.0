import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import requests


def main():
    url = sys.argv[1]
    destination = sys.argv[2]
    size = int(sys.argv[3])
    chunk_size = 8 * 1024 * 1024
    ranges = [(start, min(start + chunk_size, size) - 1) for start in range(0, size, chunk_size)]
    fd = os.open(destination, os.O_CREAT | os.O_RDWR, 0o644)
    os.ftruncate(fd, size)

    def fetch(bounds):
        start, end = bounds
        expected = end - start + 1
        last_error = None
        for attempt in range(10):
            try:
                response = requests.get(url, headers={'Range': f'bytes={start}-{end}'}, timeout=(20, 180))
                if response.status_code == 206 and len(response.content) == expected:
                    written = os.pwrite(fd, response.content, start)
                    if written == expected:
                        return start, expected
                last_error = f'HTTP {response.status_code}, {len(response.content)}/{expected}'
            except Exception as exc:
                last_error = str(exc)[:180]
            time.sleep(min(2 ** attempt, 15))
        raise RuntimeError(f'chunk {start}-{end} failed: {last_error}')

    completed = 0
    with ThreadPoolExecutor(max_workers=10) as pool:
        futures = [pool.submit(fetch, bounds) for bounds in ranges]
        for future in as_completed(futures):
            start, length = future.result()
            completed += length
            print(f'{completed}/{size} bytes; chunk {start} complete', flush=True)
    os.close(fd)
    print('saved', destination, os.path.getsize(destination))


if __name__ == '__main__':
    main()
