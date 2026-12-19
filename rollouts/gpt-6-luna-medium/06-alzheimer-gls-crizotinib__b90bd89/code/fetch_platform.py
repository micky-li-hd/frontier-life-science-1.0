import requests,concurrent.futures,os
url='https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL24nnn/GPL24170/soft/GPL24170_family.soft.gz'
size=10124800; step=131072; folder='data/raw/gpl24170parts';os.makedirs(folder,exist_ok=True)
def part(lo):
 hi=min(lo+step-1,size-1);p=f'{folder}/{lo}'
 if os.path.exists(p) and os.path.getsize(p)==hi-lo+1:return True
 for attempt in range(5):
  try:
   r=requests.get(url+'?part='+str(lo)+'&try='+str(attempt),headers={'Range':f'bytes={lo}-{hi}'},timeout=20)
   if r.status_code==206 and len(r.content)==hi-lo+1:open(p,'wb').write(r.content);return True
  except requests.RequestException:pass
 return False
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:res=list(ex.map(part,range(0,size,step)))
print('parts',sum(res),len(res))
if all(res):
 with open('data/raw/GPL24170.soft.gz','wb') as f:
  for lo in range(0,size,step):f.write(open(f'{folder}/{lo}','rb').read())
