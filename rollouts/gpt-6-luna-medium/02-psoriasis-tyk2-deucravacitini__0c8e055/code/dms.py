import requests,pandas as pd,io,os
for urn in ['00001270-a-1','00001270-a-4','00001270-a-6','00001271-a-1']:
 path='/app/data/raw/'+urn+'.csv'
 if not os.path.exists(path):
  r=requests.get('https://api.mavedb.org/api/v1/score-sets/urn:mavedb:'+urn+'/scores',timeout=60);r.raise_for_status();open(path,'wb').write(r.content)
 d=pd.read_csv(path)
 print('\n',urn,'rows',len(d),'scored',d.score.notna().sum())
 print(d[d.hgvs_pro.isin(['p.Pro1104Ala','p.Ile684Ser','p.Val362Phe','p.Pro1104Pro','p.Ile684Ile','p.Val362Val','p.Pro1104Ter'])][['hgvs_pro','score','se']].to_string(index=False))
 for label,mask in [('stop',d.hgvs_pro.str.endswith('Ter',na=False)),('synonymous',d.hgvs_pro.str.extract(r'^p\.([A-Za-z]{3})\d+([A-Za-z]{3})$').apply(lambda x:x[0]==x[1],axis=1))]:
  v=d.loc[mask,'score'].dropna()
  print(label,'n',len(v),'median',round(v.median(),4),'quartiles',v.quantile([.25,.75]).round(4).tolist())
