import requests,concurrent.futures,os,time
jobs={'GSE1297.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE1nnn/GSE1297/matrix/GSE1297_series_matrix.txt.gz','GPL96.annot.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz','GSE28146.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28146/matrix/GSE28146_series_matrix.txt.gz'}
def get(item):
 name,url=item
 r=requests.get(url,headers={'Range':'bytes=0-0'},timeout=30); r.raise_for_status()
 size=int(r.headers['Content-Range'].split('/')[-1]); print(name,size,flush=True)
 def part(start):
  end=min(start+131071,size-1)
  for attempt in range(5):
   try:
    q=requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=50)
    if q.status_code==206 and len(q.content)==end-start+1: return q.content
    print('bad',q.status_code,len(q.content),flush=True)
   except Exception as e: print(type(e).__name__,flush=True)
  raise RuntimeError(start)
 with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex: chunks=list(ex.map(part,range(0,size,131072)))
 open('data/raw/'+name,'wb').write(b''.join(chunks))
 print('done',name,flush=True)
import sys
for s in sys.argv[1:]:
 n=s[3:]; p=n[:-3]
 url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{p}nnn/{s}/matrix/{s}_series_matrix.txt.gz'
 for trial in range(4):
  try: get((s+'.gz',url)); break
  except Exception as e: print('retry',s,repr(e),flush=True)
