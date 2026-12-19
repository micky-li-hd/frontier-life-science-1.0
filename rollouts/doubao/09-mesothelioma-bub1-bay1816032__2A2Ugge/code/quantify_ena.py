import argparse
import gzip
import json
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

ROOT = Path('/app')
WORK = ROOT / 'data/work/rna_subsets'
OUTPUT = ROOT / 'analysis/rna_seq_salmon'
LOGS = ROOT / 'analysis/logs'
WORK.mkdir(parents=True, exist_ok=True)
OUTPUT.mkdir(parents=True, exist_ok=True)


def download_reads_once(url, destination, requested_reads):
    response = requests.get('https://' + url, stream=True, timeout=(30, 180))
    response.raise_for_status()
    response.raw.decode_content = False
    written_lines = 0
    with gzip.GzipFile(fileobj=response.raw) as compressed, destination.open('wb') as output_handle:
        for _ in range(requested_reads * 4):
            line = compressed.readline()
            if not line:
                break
            output_handle.write(line)
            written_lines += 1
    response.close()
    if written_lines % 4:
        raise RuntimeError(f'Incomplete FASTQ record in {url}: {written_lines} lines')
    return written_lines // 4


def download_reads(url, destination, requested_reads):
    last_error = None
    for attempt in range(6):
        try:
            return download_reads_once(url, destination, requested_reads)
        except (requests.RequestException, OSError, EOFError) as error:
            last_error = error
            print(f'Retry {attempt + 1}/6 for {url}: {type(error).__name__}', flush=True)
            time.sleep(min(2 ** attempt, 20))
    raise last_error


def process_run(run, requested_reads, threads):
    run_accession = run.run_accession
    output_directory = OUTPUT / run_accession
    meta_path = output_directory / 'aux_info/meta_info.json'
    if meta_path.exists():
        metadata = json.loads(meta_path.read_text())
        return {'run_accession': run_accession, 'status': 'already_complete', **metadata}
    mate1 = WORK / f'{run_accession}_1.fastq'
    mate2 = WORK / f'{run_accession}_2.fastq'
    with ThreadPoolExecutor(max_workers=2) as executor:
        future1 = executor.submit(download_reads, run.mate1, mate1, requested_reads)
        future2 = executor.submit(download_reads, run.mate2, mate2, requested_reads)
        count1 = future1.result()
        count2 = future2.result()
    if count1 != count2 or count1 < requested_reads:
        raise RuntimeError(f'Unequal or truncated read counts for {run_accession}: {count1}, {count2}')
    command = [
        str(ROOT / 'tools/rna-env/bin/salmon'), 'quant',
        '-i', str(ROOT / 'data/raw/transcriptome/salmon_index'),
        '-l', 'A', '-1', str(mate1), '-2', str(mate2),
        '-o', str(output_directory), '-p', str(threads), '--validateMappings',
    ]
    log_path = LOGS / f'salmon_{run_accession}.log'
    with log_path.open('w') as log_handle:
        completed = subprocess.run(command, stdout=log_handle, stderr=subprocess.STDOUT)
    if completed.returncode != 0:
        raise RuntimeError(f'Salmon failed for {run_accession}; see {log_path}')
    metadata = json.loads(meta_path.read_text())
    summary = {
        'run_accession': run_accession,
        'cell_line': run.cell_line,
        'condition': run.condition,
        'replicate': run.replicate,
        'requested_read_pairs': requested_reads,
        'downloaded_read_pairs': count1,
        **metadata,
    }
    (output_directory / 'subset_summary.json').write_text(json.dumps(summary, indent=2))
    mate1.unlink(missing_ok=True)
    mate2.unlink(missing_ok=True)
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--runs', nargs='*')
    parser.add_argument('--reads', type=int, default=2000000)
    parser.add_argument('--threads', type=int, default=6)
    parser.add_argument('--summary-tag', default='all')
    args = parser.parse_args()
    manifest = pd.read_csv(ROOT / 'analysis/tables/bub1_perturbation_run_manifest.csv')
    if args.runs:
        manifest = manifest[manifest.run_accession.isin(args.runs)]
    summaries = []
    for run in manifest.itertuples(index=False):
        print(f'Processing {run.run_accession} {run.cell_line} {run.condition} rep {run.replicate}', flush=True)
        summary = process_run(run, args.reads, args.threads)
        summaries.append(summary)
        print(json.dumps({key: summary.get(key) for key in ['run_accession', 'num_processed', 'num_mapped', 'percent_mapped']}), flush=True)
    pd.DataFrame(summaries).to_csv(ROOT / f'analysis/tables/rna_subset_quantification_qc_{args.summary_tag}.csv', index=False)


if __name__ == '__main__':
    main()
