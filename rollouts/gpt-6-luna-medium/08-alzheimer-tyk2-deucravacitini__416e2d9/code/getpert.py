import requests,time,gzip,re,os
for g in ['GSE146102','GSE146103','GSE262211']:
 base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:6]}nnn/{g}/'
 for path in ['soft/'+g+'_family.soft.gz','suppl/']:
  for i in range(6):
   try:
    r=requests.get(base+path,timeout=15)
    if r.status_code==200:break
   except Exception:pass
   time.sleep(1)
  print(g,path,r.status_code,len(r.content),flush=True)
  if r.status_code!=200:continue
  if path.endswith('gz'):
   open('/app/data/raw/'+g+'.soft.gz','wb').write(r.content)
   t=gzip.decompress(r.content).decode()
   for s in t.split('^SAMPLE = ')[1:]:
    print(s.splitlines()[0],re.findall(r'!Sample_(?:title|characteristics_ch1) = (.*)',s)[:12],flush=True)
  else:print(re.findall(r'href="([^"]+)"',r.text)[:40],flush=True)
