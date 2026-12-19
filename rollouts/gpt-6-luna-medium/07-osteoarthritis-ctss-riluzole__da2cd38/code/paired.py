import pandas as pd,numpy as np,re,itertools
from scipy import stats
d=pd.read_csv('paired_ctss.csv');d['value']=pd.to_numeric(d.value)
d[['donor','state']]=d.title.str.extract(r'RAAK_(\d+)_(\w+)')
print('states',d.state.value_counts().to_dict(),'range',d.value.min(),d.value.max())
p=d.pivot(index='donor',columns='state',values='value').dropna(subset=['OA','Preserved'])
diff=p.OA-p.Preserved
print('pairs',len(diff),'means OA preserved',p.OA.mean(),p.Preserved.mean(),'difference',diff.mean(),'median',diff.median(),'positive',int((diff>0).sum()),'wilcoxon',stats.wilcoxon(diff).pvalue)
rng=np.random.default_rng(4);boot=rng.choice(diff.to_numpy(),(20000,len(diff))).mean(axis=1)
print('paired bootstrap CI',np.quantile(boot,[.025,.975]))
print('healthy mean',d.loc[d.state=='Healthy','value'].mean())
print(p[['OA','Preserved']].round(3).to_string())
