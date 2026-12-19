import pandas as pd,numpy as np
from scipy.stats import false_discovery_control
d=pd.read_csv('/app/analysis/tables/pseudobulk.csv')
r=pd.read_csv('/app/analysis/tables/brain_results.csv')
r['q_all32']=false_discovery_control(r.p_perm.to_numpy())
print(r[r.gene.isin(['IFITM3','OAS3'])][['celltype','gene','beta','p_perm','q_all32']].round(4).to_string(index=False))
for ct in ['All','Micro/Macro/T','Astro','ExcN']:
 v=d[d.celltype==ct].copy()
 v.age=v.age.fillna(v.age.median())
 def fit(w,g):
  x=pd.concat([pd.Series(1.,index=w.index),w.age,pd.get_dummies(w[['sex','block']],drop_first=True,dtype=float),(w.stage>0).astype(float)],axis=1).to_numpy(float)
  y=np.log2((w[g]+.5)/(w.library+1)*1e6)
  return np.linalg.lstsq(x,y,rcond=None)[0][-1]
 for g in ['IFITM3','OAS3']:
  vals=[fit(v[v.block!=b],g) for b in v.block.unique()]
  print(ct,g,'median-imputed full',round(fit(v,g),3),'leave-block-out range',np.round([min(vals),max(vals)],3))
r.to_csv('/app/analysis/tables/brain_fdr.csv',index=False)
