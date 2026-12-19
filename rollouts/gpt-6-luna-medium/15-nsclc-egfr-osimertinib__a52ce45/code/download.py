import requests,concurrent.futures,os,sys,time
url,out=sys.argv[1:]
r=requests.get(url,headers={'Range':'bytes=0-0'},timeout=60)
size=int(r.headers['Content-Range'].split('/')[-1]); print(size,flush=True)
step=1024*1024
def get(i):
 end=min(size-1,i+step-1)
 for attempt in range(4):
  try:
   r=requests.get(url,headers={'Range':f'bytes={i}-{end}'},timeout=180)
   if r.status_code!=206 or len(r.content)!=end-i+1: raise ValueError((r.status_code,len(r.content)))
   with open(out,'r+b') as f: f.seek(i); f.write(r.content)
   return
  except Exception as e:
   if attempt==3: raise
   time.sleep(2)
with open(out,'wb') as f: f.truncate(size)
with concurrent.futures.ThreadPoolExecutor(max_workers=24) as ex:
 list(ex.map(get,range(0,size,step)))
print('complete',out,flush=True)
