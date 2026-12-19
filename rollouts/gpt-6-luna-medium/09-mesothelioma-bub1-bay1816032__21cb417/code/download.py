import requests,os,time,concurrent.futures
u='https://api.github.com/repos/jhrcook/tidy_Achilles/git/blobs/0fdbc1ed82f6e977ff88586de654e41bf9d8f99a'
N=69238589; B=2000000
os.makedirs('/app/data/chunks',exist_ok=True)
def f(start):
 end=min(start+B,N)-1; path=f'/app/data/chunks/{start:09d}'
 if os.path.exists(path) and os.path.getsize(path)==end-start+1:return
 for attempt in range(4):
  try:
   r=requests.get(u,headers={'Accept':'application/vnd.github.raw+json','Range':f'bytes={start}-{end}'},timeout=50)
   if r.status_code!=206 or len(r.content)!=end-start+1 or r.headers.get('Content-Range')!=f'bytes {start}-{end}/{N}':
    print('bad',start,r.status_code,len(r.content),r.headers.get('Content-Range'),flush=True);continue
   open(path,'wb').write(r.content);print('ok',start,flush=True);return
  except Exception as e:print('err',start,str(e)[:100],flush=True)
 print('failed',start,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as e:list(e.map(f,range(0,N,B)))
print('done',flush=True)
