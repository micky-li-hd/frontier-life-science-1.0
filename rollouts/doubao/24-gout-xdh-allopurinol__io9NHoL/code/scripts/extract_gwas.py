import csv, gzip, io, json, sys, time, zlib
from pathlib import Path
import requests, pysam

ROOT=Path('/app/analysis')
OUT=ROOT/'raw'/'gwas'
FILES={
 'urate': {
  'url':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90319001-GCST90320000/GCST90319906/harmonised/GCST90319906.h.tsv.gz',
  'index':str(OUT/'GCST90319906.h.tsv.gz.tbi'),
 },
 'gout': {
  'url':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90399001-GCST90400000/GCST90399701/harmonised/GCST90399701.h.tsv.gz',
  'index':str(OUT/'GCST90399701.h.tsv.gz.tbi'),
 }
}
# GRCh38 XDH ENSG00000158125, with 1 Mb flanks.
START=30_334_320
END=32_414_756

def initial_header(url):
 for attempt in range(8):
  try:
   r=requests.get(url,headers={'Range':'bytes=0-131071'},timeout=90)
   if r.status_code not in (200,206): raise RuntimeError(f'HTTP {r.status_code}')
   d=zlib.decompressobj(16+zlib.MAX_WBITS)
   text=d.decompress(r.content).decode('utf-8',errors='replace')
   first=text.splitlines()[0]
   if first.startswith('chromosome\t'):
    return first
   raise RuntimeError('No header in first block: '+first[:100])
  except Exception as e:
   print('header retry',attempt+1,repr(e),flush=True)
   time.sleep(2+attempt)
 raise RuntimeError('Could not obtain header')

for name,cfg in FILES.items():
 header=initial_header(cfg['url'])
 cols=header.split('\t')
 (OUT/f'{name}_header.txt').write_text(header+'\n')
 print(name,'columns',len(cols),cols,flush=True)
 for attempt in range(6):
  try:
   tabix=pysam.TabixFile(cfg['url'],index=cfg['index'])
   rows=[]
   for line in tabix.fetch('2',START-1,END):
    fields=line.rstrip('\n').split('\t')
    if len(fields)!=len(cols):
     raise RuntimeError(f'field mismatch {len(fields)} != {len(cols)}')
    rows.append(fields)
   out=OUT/f'{name}_xdh_locus.tsv.gz'
   with gzip.open(out,'wt',compresslevel=6) as fh:
    w=csv.writer(fh,delimiter='\t',lineterminator='\n')
    w.writerow(cols); w.writerows(rows)
   print(name,'region',START,END,'rows',len(rows),'wrote',out,flush=True)
   break
  except Exception as e:
   print(name,'fetch retry',attempt+1,repr(e),flush=True)
   time.sleep(3+attempt)
 else:
  raise RuntimeError(f'failed {name}')
