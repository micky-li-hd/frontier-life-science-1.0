import requests,concurrent.futures,re,csv,pandas as pd,numpy as np
from scipy import stats
probes=['ILMN_1743032','ILMN_1663873','ILMN_1784459','ILMN_2092933','ILMN_1681886','ILMN_1674785','ILMN_1742840','ILMN_1693148']
genes=['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1a','COL2A1b','ACAN']
meta=pd.read_csv('paired_ctss.csv')
def get(row):
 for _ in range(3):
  try:
   s=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':row.accession,'targ':'self','form':'text','view':'full'},timeout=35).text
   vals={p:float(v) for p,v in re.findall(r'^(ILMN_\d+)\t([^\t\r\n]+)',s,re.M) if p in probes}
   if len(vals)==len(probes):return [row.title]+[vals[p] for p in probes]
  except:pass
 return [row.title]+[np.nan]*len(probes)
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:out=list(ex.map(get,meta.itertuples()))
d=pd.DataFrame(out,columns=['title']+genes);d.to_csv('paired_controls.csv',index=False)
print('missing',d.isna().sum().sum())
d[['donor','state']]=d.title.str.extract(r'RAAK_(\d+)_(\w+)')
for g in genes:
 p=d.pivot(index='donor',columns='state',values=g).dropna(subset=['OA','Preserved'])
 v=p.OA-p.Preserved
 print(g,'n',len(v),'mean difference',round(v.mean(),4),'positive',int((v>0).sum()),'Wilcoxon p',round(stats.wilcoxon(v).pvalue,5))
