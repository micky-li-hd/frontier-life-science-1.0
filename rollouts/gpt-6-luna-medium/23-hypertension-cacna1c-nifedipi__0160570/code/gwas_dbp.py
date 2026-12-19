import requests,csv,io,math,subprocess,time
url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90029001-GCST90030000/GCST90029010/GCST90029010_buildGRCh37.tsv'
s=requests.Session()
def fetch(a,b):
 for attempt in range(5):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=60)
   assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {a}-'),(r.status_code,r.headers)
   return r.content
  except Exception as e:
   print('retry',a,str(e)[:100],flush=True); time.sleep(1)
 raise RuntimeError('range unavailable')

size=int(requests.get(url,headers={'Range':'bytes=0-0'},timeout=60).headers['Content-Range'].split('/')[-1]); lo,hi=0,size
while hi-lo>1000000:
 mid=(lo+hi)//2
 buf=fetch(mid,mid+4095)
 lines=buf.split(b'\n')[1:]
 for line in lines:
  try:
   x=line.split(b'\t'); c=int(x[1]); p=int(x[2]); break
  except: continue
 else: raise ValueError('no row')
 if (c,p)<(12,2079952): lo=mid
 else: hi=mid
print('approx byte interval',lo,hi,flush=True)
out=[]; pos=lo; tail=b''
while True:
 buf=fetch(pos,min(pos+999999,size-1)); pos+=len(buf)
 lines=(tail+buf).split(b'\n'); tail=lines.pop()
 done=False
 for line in lines:
  x=line.decode().split('\t')
  try: c=int(x[1]); p=int(x[2])
  except: continue
  if (c,p)>(12,2802108): done=True; break
  if c==12 and 2079952<=p<=2802108: out.append(x)
 if done or not buf: break
with open('cacna1c_dbp.tsv','w') as f:
 f.write('variant_id\tchromosome\tposition\teffect_allele\tother_allele\tREF\tEAF\tbeta\tSE\tp\tn\tINFO\n')
 for x in out: f.write('\t'.join(x)+'\n')
print('rows',len(out))
for filt in [out,[x for x in out if float(x[11])>=0.8 and 0.01<=float(x[6])<=0.99]]:
 print('filtered n',len(filt),'best',sorted(filt,key=lambda x:float(x[9]))[:5])
 print('p<5e-8',sum(float(x[9])<5e-8 for x in filt))
