import concurrent.futures
import gzip
import sys
import os
from pathlib import Path

import pandas as pd
import requests

ROOT = Path('/app')
SHEET_PATH = os.environ.get('SAMPLE_SHEET', ROOT / 'analysis/processed/cml_fusion_sample_sheet.tsv')
SHEET = pd.read_csv(SHEET_PATH, sep='\t').set_index('gsm')
OUTDIR = ROOT / 'analysis/raw/fastq_prefix'
OUTDIR.mkdir(parents=True, exist_ok=True)


def fetch_mate(url, output, n_reads):
    if output.exists():
        with gzip.open(output, 'rt') as handle:
            count = sum(1 for line in handle if line.startswith('@'))
        if count >= n_reads:
            return count, output.stat().st_size, True
    response = requests.get(url, stream=True, timeout=(30, 180))
    response.raise_for_status()
    response.raw.decode_content = False
    count = 0
    temporary = output.with_suffix('.part.gz')
    with gzip.GzipFile(fileobj=response.raw, mode='rb') as source, gzip.open(temporary, 'wt', compresslevel=1) as target:
        while count < n_reads:
            lines = [source.readline() for _ in range(4)]
            if not lines[0] or not lines[3]:
                break
            if not lines[0].startswith(b'@'):
                raise ValueError(f'unexpected FASTQ header: {lines[0][:80]!r}')
            target.writelines(line.decode() for line in lines)
            count += 1
    response.close()
    temporary.replace(output)
    return count, output.stat().st_size, False


def main():
    n_reads = int(sys.argv[1])
    gsms = sys.argv[2:]
    for gsm in gsms:
        row = SHEET.loc[gsm]
        outputs = [OUTDIR / f'{gsm}_1.fastq.gz', OUTDIR / f'{gsm}_2.fastq.gz']
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as executor:
            futures = [executor.submit(fetch_mate, row[f'fastq{mate}_url'], outputs[mate - 1], n_reads)
                       for mate in [1, 2]]
            results = [future.result() for future in futures]
        print(gsm, row['run_accession'], row['group'], 'pairs_requested', n_reads,
              'mates', results, flush=True)


if __name__ == '__main__':
    main()
