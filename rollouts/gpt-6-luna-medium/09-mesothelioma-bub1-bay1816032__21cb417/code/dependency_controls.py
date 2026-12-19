import pandas as pd,numpy as np
from scipy.stats import spearmanr,mannwhitneyu,rankdata
z=pd.read_csv('/app/analysis/tables/dependency.csv',index_col=0).dropna(subset=['BUB1','OncotreePrimaryDisease','core'])
m=z.OncotreePrimaryDisease.eq('Pleural Mesothelioma')
l=z.OncotreePrimaryDisease.eq('Non-Small Cell Lung Cancer')
rng=np.random.default_rng(42)
def diff(a,b):
 boot=[np.median(rng.choice(a,len(a)))-np.median(rng.choice(b,len(b))) for _ in range(5000)]
 return round(np.median(a)-np.median(b),3),np.round(np.quantile(boot,[.025,.975]),3)
print('raw MPM vs other',diff(z.loc[m,'BUB1'],z.loc[~m,'BUB1']))
print('raw MPM vs NSCLC',len(z[l]),diff(z.loc[m,'BUB1'],z.loc[l,'BUB1']))
med=z.groupby('OncotreePrimaryDisease').BUB1.agg(['median','count']).query('count>=5').sort_values('median')
print('MPM lineage rank',list(med.index).index('Pleural Mesothelioma')+1,'of',len(med))
X=np.column_stack([np.ones(len(z)),z.core]);coef=np.linalg.lstsq(X[~m],z.BUB1[~m],rcond=None)[0];r=z.BUB1-X@coef
print('adjusted MPM vs other',diff(r[m],r[~m]))
print('leave one MPM out adjusted difference range',np.min([np.median(r[m].drop(i))-np.median(r[~m]) for i in r[m].index]),np.max([np.median(r[m].drop(i))-np.median(r[~m]) for i in r[m].index]))
for g in ['BUB1B','MAD2L1','TTK','AURKB','PLK1','CDC20','BUB3']:
 a=rankdata(z.BUB1);b=rankdata(z[g]);X=np.column_stack([np.ones(len(z)),rankdata(z.core),pd.get_dummies(z.OncotreePrimaryDisease,drop_first=True,dtype=float)])
 a=a-X@np.linalg.lstsq(X,a,rcond=None)[0];b=b-X@np.linalg.lstsq(X,b,rcond=None)[0]
 print(g,'partial rank core + lineage',round(np.corrcoef(a,b)[0,1],3))
