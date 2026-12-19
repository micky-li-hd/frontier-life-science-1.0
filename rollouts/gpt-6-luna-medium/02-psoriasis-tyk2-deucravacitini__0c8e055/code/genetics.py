import requests,gzip,csv,time
u='https://storage.googleapis.com/finngen-public-data-r11/summary_stats/finngen_R11_L12_PSORIASIS.gz'
r=requests.get(u,stream=True,timeout=120);r.raise_for_status()
g=gzip.GzipFile(fileobj=r.raw)
head=g.readline();print(head.decode().strip(),flush=True)
n=0
with open('/app/analysis/tables/finngen_tyk2.tsv','wb') as out:
 out.write(head)
 for l in g:
  f=l.split(b'\t',3)
  if f[0]==b'19':
   p=int(f[1])
   if 10000000<=p<=10700000: out.write(l);n+=1
   if p>10700000:break
print('rows',n,flush=True)
