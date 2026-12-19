import requests,json,concurrent.futures,os,time
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352490/'
idx=json.load(open('/app/analysis/tables/tar_index.json'))
def get(x):
 f='/app/data/raw/'+x['name']
 if os.path.exists(f) and os.path.getsize(f)==x['size']: return True
 for i in range(8):
  try:
   r=requests.get(base+'suppl/GSE352490_RAW.tar',headers={'Range':f"bytes={x['offset']}-{x['offset']+x['size']-1}"},timeout=60)
   if r.status_code==206 and len(r.content)==x['size']:
    open(f,'wb').write(r.content);return True
  except requests.RequestException: pass
  time.sleep(2+i)
 return False
sel=[x for x in idx if x['name'].endswith(('_cell_feature_matrix.h5','_cell_metadata.csv.gz'))]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as e: print('downloaded',sum(e.map(get,sel)),'of',len(sel))
r=requests.get(base+'soft/GSE352490_family.soft.gz',timeout=60);print('soft',r.status_code,len(r.content));open('/app/data/raw/family.soft.gz','wb').write(r.content)
