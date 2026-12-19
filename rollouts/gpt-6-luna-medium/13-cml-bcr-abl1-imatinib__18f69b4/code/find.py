import requests,re,concurrent.futures,io,pandas as pd
base='https://lincs.hms.harvard.edu/_static/db/prod-20200624/'
def get(u):
 r=requests.get(u,timeout=40); r.raise_for_status(); return r
for typ in ['kinomescan','kinativ']:
 files=re.findall(r'href="([^"]+\.xls)"',get(base+typ+'.html').text)
 def scan(f):
  try:
   b=get(base+f).content
   m=pd.read_excel(io.BytesIO(b),sheet_name='Meta')
   title=str(m.loc[m.iloc[:,0].astype(str).str.strip()=='Title'].iloc[0,1])
   if any(t in title.lower() for t in ['imatinib','sti571','sti-571','gleevec','glivec']):
    path='/app/data/raw/'+f.split('/')[-1];open(path,'wb').write(b);print('MATCH',title,base+f,flush=True)
  except Exception as e: print('ERROR',f,str(e)[:70],flush=True)
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex: list(ex.map(scan,files))
 print('scanned',typ,len(files),flush=True)
