import requests,concurrent.futures,sys,os,time
name=sys.argv[1]; n=name[3:]; url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{n[:-3]}nnn/{name}/matrix/{name}_series_matrix.txt.gz'
size=int(sys.argv[2]); folder='data/raw/parts_'+name;os.makedirs(folder,exist_ok=True)
step=65536
def part(start):
 end=min(start+step-1,size-1); path=f'{folder}/{start}'
 if os.path.exists(path) and os.path.getsize(path)==end-start+1:return True
 for attempt in range(3):
  try:
   # Slight overlap on retries avoids unreliable partial response cache entries.
   lo=max(0,start-attempt*17); hi=min(size-1,end+attempt*13)
   r=requests.get(url,headers={'Range':f'bytes={lo}-{hi}'},timeout=15)
   if r.status_code==206 and len(r.content)==hi-lo+1:
    open(path,'wb').write(r.content[start-lo:end-lo+1]);return True
  except requests.RequestException: pass
 return False
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex: results=list(ex.map(part,range(0,size,step)))
print('complete parts',sum(results),'of',len(results),flush=True)
if all(results):
 with open('data/raw/'+name+'.gz','wb') as out:
  for start in range(0,size,step):out.write(open(f'{folder}/{start}','rb').read())
