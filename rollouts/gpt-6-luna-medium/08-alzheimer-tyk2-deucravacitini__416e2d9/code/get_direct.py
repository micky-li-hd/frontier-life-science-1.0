import requests,json,os,time,concurrent.futures,gzip,re
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352490/'
for i in range(5):
 try:
  r=requests.get(base+'soft/GSE352490_family.soft.gz',timeout=20);r.raise_for_status()
  b=gzip.decompress(r.content).decode();open('/app/data/raw/family.soft.gz','wb').write(r.content);break
 except Exception: time.sleep(2)
idx=json.load(open('/app/analysis/tables/tar_index.json'))
sel=[x for x in idx if x['name'].endswith(('_cell_feature_matrix.h5','_cell_metadata.csv.gz'))]
def get(x):
 n=x['name']; acc=n.split('_')[0];f='/app/data/raw/'+n
 if os.path.exists(f) and os.path.getsize(f)==x['size']:return True
 u=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10157nnn/{acc}/suppl/{n}'
 for i in range(4):
  try:
   r=requests.get(u,timeout=25)
   if r.status_code==200 and len(r.content)==x['size']:
    open(f,'wb').write(r.content);return True
   print(n,r.status_code,len(r.content),flush=True)
  except Exception as e: print(n,str(e)[:70],flush=True)
  time.sleep(2)
 return False
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as e:print('success',sum(e.map(get,sel)),len(sel),flush=True)
