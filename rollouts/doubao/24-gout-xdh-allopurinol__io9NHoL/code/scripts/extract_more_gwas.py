import csv, gzip, time, zlib
from pathlib import Path
import requests, pysam
ROOT=Path('/app/analysis'); OUT=ROOT/'raw'/'gwas'
DATASETS={
 'urate_cross':('GCST90319904','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90319001-GCST90320000/GCST90319904/harmonised/GCST90319904.h.tsv.gz'),
 'urate_2021':('GCST90018977','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018977/harmonised/GCST90018977.h.tsv.gz'),
 'gout_2023':('GCST90129442','https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90129001-GCST90130000/GCST90129442/harmonised/GCST90129442.h.tsv.gz'),
}

def get(url, binary=False, attempts=10):
 last=None
 for attempt in range(attempts):
  try:
   r=requests.get(url,timeout=120)
   if r.ok: return r.content if binary else r.text
   last=RuntimeError(f'HTTP {r.status_code}')
  except Exception as e: last=e
  print('GET retry',attempt+1,url.split('/')[-1],repr(last),flush=True)
  time.sleep(min(2+attempt,10))
 raise last

def get_index(url,path):
 if path.exists() and path.stat().st_size>10000: return
 content=get(url+'.tbi',binary=True)
 path.write_bytes(content)
 print('index',path,len(content),flush=True)

def get_header(url):
 for attempt in range(10):
  try:
   r=requests.get(url,headers={'Range':'bytes=0-131071'},timeout=120)
   if r.status_code not in (200,206): raise RuntimeError(f'HTTP {r.status_code}')
   text=zlib.decompressobj(16+zlib.MAX_WBITS).decompress(r.content).decode(errors='replace')
   first=text.splitlines()[0]
   if first.startswith('chromosome\t'): return first
  except Exception as e: print('header retry',attempt+1,repr(e),flush=True)
  time.sleep(3+attempt)
 raise RuntimeError('header failed')

for name,(acc,url) in DATASETS.items():
 print('\nDATASET',name,acc,flush=True)
 meta=get(url+'-meta.yaml')
 (OUT/f'{name}_meta.yaml').write_text(meta)
 assembly=[x for x in meta.splitlines() if x.startswith('genome_assembly:')]
 print('assembly',assembly,flush=True)
 idx=OUT/f'{acc}.h.tsv.gz.tbi'
 get_index(url,idx)
 header=get_header(url); cols=header.split('\t')
 (OUT/f'{name}_header.txt').write_text(header+'\n')
 print('columns',cols,flush=True)
 for attempt in range(8):
  try:
   tabix=pysam.TabixFile(url,index=str(idx))
   rows=[line.split('\t') for line in tabix.fetch('2',29_999_999,33_000_000)]
   if any(len(x)!=len(cols) for x in rows): raise RuntimeError('column mismatch')
   with gzip.open(OUT/f'{name}_xdh_locus.tsv.gz','wt') as fh:
    w=csv.writer(fh,delimiter='\t',lineterminator='\n'); w.writerow(cols); w.writerows(rows)
   print('rows',len(rows),'p_min',min(float(x[cols.index('p_value')]) for x in rows if x[cols.index('p_value')] not in ('','NA')),flush=True)
   break
  except Exception as e:
   print('fetch retry',attempt+1,repr(e),flush=True); time.sleep(4+attempt)
 else: raise RuntimeError('fetch failed '+name)
