import requests,concurrent.futures,time
g='GSE146102';n='GSE146102_Table_Normalized_counts_RN19132_AEC.txt.gz'
u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/{g}/suppl/{n}'
def fetch(a):
 b=min(a+262144,3394763)-1
 for i in range(8):
  try:
   r=requests.get(u,headers={'Range':f'bytes={a}-{b}'},timeout=30,stream=True)
   if r.status_code==206:
    data=b''.join(r.iter_content(65536))
    if len(data)==b-a+1:print(a,len(data),flush=True);return a,data
   r.close()
  except Exception as e:print(a,str(e)[:80],flush=True)
  time.sleep(2)
 raise RuntimeError(a)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 chunks=list(ex.map(fetch,range(0,3394763,262144)))
open('/app/data/raw/'+n,'wb').write(b''.join(b for a,b in sorted(chunks)))
import gzip
print('uncompressed',len(gzip.decompress(open('/app/data/raw/'+n,'rb').read())),flush=True)
