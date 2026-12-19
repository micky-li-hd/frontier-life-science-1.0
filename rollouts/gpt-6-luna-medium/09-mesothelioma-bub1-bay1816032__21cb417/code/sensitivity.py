import pandas as pd,numpy as np,json
from scipy.stats import rankdata,spearmanr
x=pd.read_csv('/app/analysis/tables/tcga_arms.csv',index_col=0)
x['BUB1_CNA']=pd.DataFrame(json.load(open('/app/data/segments/cna699.json'))).set_index('sampleId').value
def pc(a,b,c):
 a=rankdata(a);b=rankdata(b)
 X=np.column_stack([np.ones(len(a))]+[rankdata(v) for v in c.T])
 return np.corrcoef(a-X@np.linalg.lstsq(X,a,rcond=None)[0],b-X@np.linalg.lstsq(X,b,rcond=None)[0])[0,1]
rng=np.random.default_rng(42)
for g in ['BUB1B','MAD2L1','TTK','AURKB','PLK1','armfrac0.2','burden0.2']:
 z=x[['BUB1',g,'MKI67','PCNA','BUB1_CNA']].dropna().to_numpy()
 r=pc(z[:,0],z[:,1],z[:,2:]);boot=[]
 for i in range(1000):
  t=z[rng.integers(len(z),size=len(z))];boot.append(pc(t[:,0],t[:,1],t[:,2:]))
 print(g,'n',len(z),'partial MKI67 PCNA CNA',round(r,3),'CI',np.round(np.quantile(boot,[.025,.975]),3))
