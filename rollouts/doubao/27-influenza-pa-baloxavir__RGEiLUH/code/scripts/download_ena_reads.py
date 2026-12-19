#!/usr/bin/env python3
import csv, concurrent.futures, subprocess, sys, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
rows=list(csv.DictReader(open(ROOT/'analysis/data/ena_PRJNA1068360_runs.tsv'),delimiter='\t'))
outdir=ROOT/'analysis/data/reads/PRJNA1068360'; outdir.mkdir(parents=True,exist_ok=True)

def dl(row):
    run=row['run_accession']; url='https://'+row['fastq_ftp'].split(';')[0]
    out=outdir/f'{run}_1.fastq.gz'
    if out.exists() and out.stat().st_size>1000:
        return run,'exists',out.stat().st_size
    tmp=out.with_suffix('.tmp')
    for i in range(5):
        r=subprocess.run(['curl','-L','--fail','--retry','3','--max-time','900','-sS',url,'-o',str(tmp)],capture_output=True,text=True)
        if r.returncode==0:
            tmp.rename(out)
            return run,'ok',out.stat().st_size
        time.sleep(2*(i+1))
    return run,'FAIL '+r.stderr[-500:],0

with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
    futs=[ex.submit(dl,r) for r in rows if not r['run_accession'].startswith('SRR359')]
    for f in concurrent.futures.as_completed(futs):
        print(*f.result(),flush=True)
