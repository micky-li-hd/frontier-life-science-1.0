import requests,concurrent.futures,os,time,sys
g=sys.argv[1]; base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz'
r=requests.get(base,headers={'Range':'bytes=0-0'},timeout=60); n=int(r.headers['Content-Range'].split('/')[-1]); print(n,flush=True)
d=f'data/raw/{g}.parts'; os.makedirs(d,exist_ok=True)
size=1024*1024
def get(i):
 p=f'{d}/{i:04d}'; a=i*size; b=min(n-1,a+size-1)
 if os.path.exists(p) and os.path.getsize(p)==b-a+1:return
 for attempt in range(4):
  try:
   r=requests.get(base,headers={'Range':f'bytes={a}-{b}'},timeout=100)
   if r.status_code!=206 or len(r.content)!=b-a+1: raise ValueError((r.status_code,len(r.content)))
   open(p,'wb').write(r.content); return
  except Exception as e: print(i,str(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=16) as ex: list(ex.map(get,range((n+size-1)//size)))
if all(os.path.exists(f'{d}/{i:04d}') for i in range((n+size-1)//size)):
 with open(f'data/raw/{g}.gz','wb') as out:
  for i in range((n+size-1)//size): out.write(open(f'{d}/{i:04d}','rb').read())
 print('complete',flush=True)
