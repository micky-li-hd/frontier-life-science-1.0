import requests,concurrent.futures,os,time
base='https://ftp.ncbi.nlm.nih.gov/geo/'
files={ 'GSE43696':('series/GSE43nnn/GSE43696/matrix/GSE43696_series_matrix.txt.gz'), 'GSE63142':'series/GSE63nnn/GSE63142/matrix/GSE63142_series_matrix.txt.gz', 'GPL6480':'platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz','GSE67472':'series/GSE67nnn/GSE67472/matrix/GSE67472_series_matrix.txt.gz','GPL16311':'platforms/GPL16nnn/GPL16311/annot/GPL16311.annot.gz'}
def fetch(k):
 u=base+files[k]; size=int(requests.head(u,timeout=30).headers['Content-Length']); step=100000
 def chunk(i):
  for attempt in range(5):
   try:
    r=requests.get(u,headers={'Range':f'bytes={i}-{min(i+step-1,size-1)}'},timeout=40)
    if r.status_code==206 and len(r.content)==min(step,size-i):return r.content
   except Exception: pass
  raise RuntimeError((k,i,r.status_code,len(r.content)))
 with concurrent.futures.ThreadPoolExecutor(max_workers=24) as ex:
  with open('analysis/'+k+'.full.gz','wb') as f:
   for b in ex.map(chunk,range(0,size,step)):f.write(b)
 print(k,size,flush=True)
import sys
for k in sys.argv[1:]:fetch(k)
