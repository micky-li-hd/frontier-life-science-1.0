import requests,concurrent.futures,os,time
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90077001-GCST90078000/GCST90077745/GCST90077745_buildGRCh38.tsv.gz'
size=15401140; step=500000
def get(i):
 a=i*step;b=min(size-1,a+step-1); path=f'/app/analysis/part{i:02}'
 if os.path.exists(path) and os.path.getsize(path)==b-a+1:return True
 for attempt in range(4):
  try:
   r=requests.get(u,headers={'Range':f'bytes={a}-{b}'},timeout=(15,35))
   if r.status_code==206 and len(r.content)==b-a+1:
    open(path,'wb').write(r.content);print(i,'ok',flush=True);return True
   print(i,r.status_code,len(r.content),flush=True)
  except Exception as e: print(i,type(e).__name__,flush=True)
 return False
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex: ok=list(ex.map(get,range((size+step-1)//step)))
print('complete',sum(ok),len(ok))
if all(ok):
 with open('/app/data/raw/GCST90077745.tsv.gz','wb') as out:
  for i in range(len(ok)):
   out.write(open(f'/app/analysis/part{i:02}','rb').read())
 import gzip
 with gzip.open('/app/data/raw/GCST90077745.tsv.gz','rt') as f: print('header',next(f).strip()); print('sample',next(f).strip()[:200])
