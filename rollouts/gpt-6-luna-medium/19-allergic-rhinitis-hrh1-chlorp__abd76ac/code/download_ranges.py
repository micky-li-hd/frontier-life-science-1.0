import requests,concurrent.futures,os,sys
u=sys.argv[1].replace('ftp://','https://')
name=u.split('/')[-1]; dest='/app/data/raw/'+name
r=requests.get(u,headers={'Range':'bytes=0-0'},timeout=25)
size=int(r.headers['Content-Range'].split('/')[-1])
step=1000000
def fetch(start):
 end=min(size-1,start+step-1)
 part=dest+'.part'+str(start)
 if os.path.exists(part) and os.path.getsize(part)==end-start+1:return
 for attempt in range(4):
  try:
   r=requests.get(u,headers={'Range':f'bytes={start}-{end}'},timeout=35)
   if r.status_code==206 and len(r.content)==end-start+1:
    open(part,'wb').write(r.content);return
  except Exception: pass
 raise RuntimeError(start)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:list(ex.map(fetch,range(0,size,step)))
with open(dest,'wb') as f:
 for start in range(0,size,step):
  part=dest+'.part'+str(start);f.write(open(part,'rb').read());os.remove(part)
print(name,size)
