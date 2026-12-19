#!/usr/bin/env python3
import csv,gzip,io,time,requests,concurrent.futures
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
rows=list(csv.DictReader(open(ROOT/'analysis/data/ena_PRJNA1068360_runs.tsv'),delimiter='\t'))
rawdir=ROOT/'analysis/data/read_ranges'; rawdir.mkdir(parents=True,exist_ok=True)
outdir=ROOT/'analysis/data/reads_prefix'; outdir.mkdir(parents=True,exist_ok=True)
have={p.name.split('_50k')[0] for p in outdir.glob('*_50k.fastq.gz')}
targets=[r for r in rows if r['run_accession'] not in have]
print('targets',len(targets),[r['run_accession'] for r in targets],flush=True)

def fetch(r):
    run=r['run_accession']; url='https://'+r['fastq_ftp'].split(';')[0]
    total=int(r['fastq_bytes'].split(';')[0])
    raw=rawdir/f'{run}.range.gz'; out=outdir/f'{run}_50k.fastq.gz'
    want=min(total,12_000_000)
    if not raw.exists() or raw.stat().st_size<min(want,1_000_000):
        ok=False
        for attempt in range(6):
            try:
                with requests.get(url,headers={'Range':f'bytes=0-{want-1}','User-Agent':'Mozilla/5.0'},stream=True,timeout=(30,180)) as resp:
                    print(run,'attempt',attempt,'status',resp.status_code,'len',resp.headers.get('Content-Length'),flush=True)
                    if resp.status_code not in (200,206):
                        time.sleep(2*(attempt+1)); continue
                    n=0
                    with open(raw,'wb') as f:
                        for chunk in resp.iter_content(262144):
                            if not chunk: continue
                            remain=want-n
                            if remain<=0: break
                            f.write(chunk[:remain]); n+=min(len(chunk),remain)
                            if n>=want: break
                    if n>500_000: ok=True
                if ok: break
            except Exception as e:
                print(run,'ERR',repr(e),flush=True); time.sleep(2*(attempt+1))
        if not ok: return run,'FETCH_FAIL',0
    # Read complete FASTQ records from the truncated gzip member.
    nrec=0
    try:
        with gzip.open(raw,'rt') as inp, gzip.open(out,'wt',compresslevel=1) as dst:
            while nrec<50000:
                lines=[]
                try:
                    for _ in range(4): lines.append(next(inp))
                except (StopIteration,EOFError): break
                if len(lines)<4: break
                dst.writelines(lines); nrec+=1
    except Exception as e:
        return run,f'GZIP_FAIL {e}',0
    return run,'ok',nrec

with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    futs=[ex.submit(fetch,r) for r in targets]
    for f in concurrent.futures.as_completed(futs): print('RESULT',*f.result(),flush=True)
