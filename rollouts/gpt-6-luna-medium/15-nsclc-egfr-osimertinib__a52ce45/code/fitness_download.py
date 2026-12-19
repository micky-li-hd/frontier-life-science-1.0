import requests,concurrent.futures,time,os
u='https://cog.sanger.ac.uk/cmp/download/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip'
size=198873260
step=1048576
def get(i):
 path=f'/app/analysis/part{i:09d}'
 if os.path.exists(path) and os.path.getsize(path)==min(step,size-i): return
 for a in range(5):
  try:
   r=requests.get(u,headers={'Range':f'bytes={i}-{min(size-1,i+step-1)}'},timeout=180)
   assert r.status_code==206 and len(r.content)==min(step,size-i),(r.status_code,len(r.content))
   open(path,'wb').write(r.content);return
  except Exception:
   if a==4: raise
   time.sleep(2)
with concurrent.futures.ThreadPoolExecutor(max_workers=48) as ex: list(ex.map(get,list(range(0,size,step))))
with open('/app/data/raw/fitness.zip','wb') as out:
 for i in range(0,size,step):
  p=f'/app/analysis/part{i:09d}';out.write(open(p,'rb').read());os.remove(p)
print('done')
