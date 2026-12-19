import requests,concurrent.futures,time,csv,gzip
url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90029001-GCST90030000/GCST90029011/GCST90029011_buildGRCh37.tsv'
def sample(i):
 a=int(995147550*i/25)
 for k in range(5):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{a+65535}'},timeout=60)
   assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {a}-')
   rows=[]
   for l in r.text.splitlines()[1:-1]:
    x=l.split('\t')
    if len(x)==12 and x[1].isdigit():
     try:
      if float(x[11])>=0.8 and 0.01<=float(x[6])<=0.99: rows.append(x)
     except ValueError: pass
   return rows
  except Exception: time.sleep(1)
 return []
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: rows=sum(ex.map(sample,range(1,25)),[])
with open('gwas_sample.tsv','w') as f:
 for x in rows: f.write('\t'.join(x)+'\n')
sig=[x for x in rows if float(x[9])<5e-8]
print('sample rows',len(rows),'significant rows',len(sig),'chromosomes',sorted(set(x[1] for x in sig),key=int))
f=gzip.open('gtex.gct.gz','rt');next(f);next(f);r=csv.DictReader(f,delimiter='\t')
for x in r:
 if x['Description'] in ['CACNA1C','CACNA1D','CACNA1S']:
  vals={k:float(v) for k,v in x.items() if k not in ['Name','Description']}
  print(x['Description'],'top tissues',sorted(vals.items(),key=lambda z:-z[1])[:8])
