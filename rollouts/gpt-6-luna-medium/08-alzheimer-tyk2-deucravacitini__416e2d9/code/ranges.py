import requests,concurrent.futures,time,os
items=[('GSE146102','GSE146102_Table_Normalized_counts_RN19132_AEC.txt.gz'),('GSE146103','GSE146103_Table_Normalized_counts_RN19132_NPh.txt.gz')]
for g,n in items:
 u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/{g}/suppl/{n}'
 for i in range(20):
  try:
   r=requests.get(u,headers={'Range':'bytes=0-0'},timeout=15)
   if r.status_code==206:total=int(r.headers['Content-Range'].split('/')[-1]);break
  except Exception:pass
  time.sleep(2)
 else:continue
 def fetch(a):
  b=min(a+262144,total)-1
  for i in range(20):
   try:
    r=requests.get(u,headers={'Range':f'bytes={a}-{b}'},timeout=30)
    if r.status_code==206 and len(r.content)==b-a+1:return a,r.content
   except Exception:pass
   time.sleep(2)
  raise RuntimeError(a)
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
  chunks=list(ex.map(fetch,range(0,total,262144)))
 open('/app/data/raw/'+n,'wb').write(b''.join(b for a,b in sorted(chunks)))
 print(g,total,flush=True)
