import requests,concurrent.futures,pathlib,time,sys
url=sys.argv[1]; dest=pathlib.Path(sys.argv[2]); size=int(sys.argv[3]); chunk=524288
parts=dest.parent/(dest.name+'.parts');parts.mkdir(exist_ok=True)
def fetch(i):
 a=i*chunk;b=min(size,(i+1)*chunk)-1;p=parts/str(i)
 if p.exists() and p.stat().st_size==b-a+1:return
 for attempt in range(5):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},timeout=55)
   if r.status_code!=206 or len(r.content)!=b-a+1: raise ValueError((r.status_code,len(r.content)))
   p.write_bytes(r.content);return
  except Exception as e: err=e;time.sleep(1)
 print('FAIL',i,str(err)[:100],flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=16) as ex:list(ex.map(fetch,range((size+chunk-1)//chunk)))
if all((parts/str(i)).exists() for i in range((size+chunk-1)//chunk)):
 with dest.open('wb') as f:
  for i in range((size+chunk-1)//chunk): f.write((parts/str(i)).read_bytes())
 print('COMPLETE',dest,dest.stat().st_size)
