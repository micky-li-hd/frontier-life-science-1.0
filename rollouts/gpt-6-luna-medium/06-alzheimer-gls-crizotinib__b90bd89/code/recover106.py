import requests,os,concurrent.futures
url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE106nnn/GSE106241/matrix/GSE106241_series_matrix.txt.gz'
folder='data/raw/parts_GSE106241'; size=5187624
def fetch(lo,hi,depth=0):
 for offset in [0,101,1009]:
  a=max(0,lo-offset); b=min(size-1,hi+offset)
  try:
   r=requests.get(url+'?range_start='+str(a),headers={'Range':f'bytes={a}-{b}'},timeout=12)
   if r.status_code==206 and len(r.content)==b-a+1:return r.content[lo-a:hi-a+1]
  except requests.RequestException: pass
 if depth<4 and hi-lo>100:
  mid=(hi+lo)//2
  x=fetch(lo,mid,depth+1); y=fetch(mid+1,hi,depth+1)
  if x and y:return x+y
 return None
def part(lo):
 path=f'{folder}/{lo}';hi=min(size-1,lo+65535)
 if os.path.exists(path):return True
 b=fetch(lo,hi)
 if b:open(path,'wb').write(b);return True
 return False
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:r=list(ex.map(part,range(0,size,65536)))
print('complete',sum(r),len(r))
if all(r):
 with open('data/raw/GSE106241.gz','wb') as f:
  for lo in range(0,size,65536):f.write(open(f'{folder}/{lo}','rb').read())
