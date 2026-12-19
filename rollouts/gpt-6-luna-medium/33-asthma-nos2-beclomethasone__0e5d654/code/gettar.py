import requests,concurrent.futures
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198683/suppl/GSE198683_RAW.tar'
n=int(requests.head(u).headers['Content-Length']);print(n,flush=True)
def get(i):
 for k in range(8):
  try:
   r=requests.get(u,headers={'Range':f'bytes={i}-{min(i+99999,n-1)}'},timeout=40)
   if r.status_code==206 and len(r.content)==min(100000,n-i):return r.content
  except Exception:pass
 raise Exception(i,r.status_code)
with concurrent.futures.ThreadPoolExecutor(max_workers=24) as e, open('analysis/GSE198683.tar','wb') as f:
 for b in e.map(get,range(0,n,100000)):f.write(b)
