import concurrent.futures
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path('/app')
sheet = pd.read_csv(sys.argv[1], sep='\t')
bytes_per_mate = int(sys.argv[2])
outdir = Path(sys.argv[3])
outdir.mkdir(parents=True, exist_ok=True)

def fetch(row, mate):
    output = outdir / f'{row.gsm}_{mate}.range.gz'
    if output.exists() and output.stat().st_size == bytes_per_mate:
        return str(output), output.stat().st_size, 'cached'
    url = row[f'fastq{mate}_url']
    command = ['curl', '-sS', '-L', '--fail', '--retry', '4', '--retry-all-errors',
               '--retry-delay', '2', '--max-time', '240', '--range', f'0-{bytes_per_mate - 1}',
               '-o', str(output), url]
    process = subprocess.run(command, capture_output=True, text=True)
    if process.returncode:
        return str(output), 0, 'ERROR ' + process.stderr[-400:]
    return str(output), output.stat().st_size, 'ok'

jobs = []
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
    for _, row in sheet.iterrows():
        for mate in [1, 2]:
            jobs.append(executor.submit(fetch, row, mate))
    for future in concurrent.futures.as_completed(jobs):
        print(future.result(), flush=True)
