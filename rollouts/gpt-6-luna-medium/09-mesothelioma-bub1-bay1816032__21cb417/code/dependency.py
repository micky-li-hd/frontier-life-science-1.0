import pandas as pd,numpy as np,tarfile,glob,os
from scipy.stats import spearmanr,mannwhitneyu,rankdata
N=69238589
paths=sorted(glob.glob('/app/data/chunks/*'))
assert sum(os.path.getsize(p) for p in paths)==N, 'download incomplete'
with open('/app/data/achilles.tar.gz','wb') as w:
 for p in paths:
  with open(p,'rb') as f:
   import shutil
   shutil.copyfileobj(f,w)
with tarfile.open('/app/data/achilles.tar.gz') as t:
 f=t.extractfile('Achilles_gene_effect.csv')
 parts=[]
 for x in pd.read_csv(f,index_col=0,chunksize=40):
  x.columns=x.columns.str.replace(r' \(\d+\)$','',regex=True)
  keep=['BUB1','BUB1B','MAD2L1','TTK','AURKB','PLK1','CDK1','RPA3','POLR2A','RPL5','PSMA1','PCNA','MCM2','RPL7','PSMB5','EEF2','RPS6','CDC20','BUB3']
  y=x[[g for g in keep if g in x]].copy()
  y['core']=y[[g for g in ['CDK1','RPA3','POLR2A','RPL5','PSMA1','PCNA','MCM2','RPL7','PSMB5','EEF2','RPS6'] if g in y]].median(axis=1)
  parts.append(y)
 z=pd.concat(parts)
m=pd.read_csv('/app/data/raw/model.csv').set_index('ModelID')
z=z.join(m[['OncotreePrimaryDisease','OncotreeLineage','CellLineName','PatientID']])
z.to_csv('/app/analysis/tables/dependency.csv')
print('matrix',z.shape,'matched disease',z.OncotreePrimaryDisease.notna().sum(),'genes',list(z.columns))
z=z.dropna(subset=['BUB1','OncotreePrimaryDisease','core'])
is_m=z.OncotreePrimaryDisease.eq('Pleural Mesothelioma')
print('MPM',is_m.sum(),'patients',z.loc[is_m,'PatientID'].nunique(),'other',(~is_m).sum())
print(z.loc[is_m,['CellLineName','BUB1','BUB1B','MAD2L1','TTK','core']].round(3).to_string())
for g in ['BUB1','BUB1B','MAD2L1','TTK','AURKB','PLK1']:
 if g not in z:continue
 a=z.loc[is_m,g].dropna();b=z.loc[~is_m,g].dropna()
 print(g,'MPM median',round(a.median(),3),'other median',round(b.median(),3),'MW',round(mannwhitneyu(a,b).pvalue,4))
# residualize BUB1 on core fitness sensitivity in non-MPM, then evaluate MPM
X=np.column_stack([np.ones(len(z)),z.core])
coef=np.linalg.lstsq(X[~is_m],z.BUB1[~is_m],rcond=None)[0]
z['resid']=z.BUB1-X@coef
a=z.loc[is_m,'resid'];b=z.loc[~is_m,'resid']
print('core regression coefficients',coef,'resid medians',a.median(),b.median(),'MW',mannwhitneyu(a,b).pvalue)
rng=np.random.default_rng(42)
d=[]
for _ in range(5000):
 d.append(np.median(rng.choice(a,len(a)))-np.median(rng.choice(b,len(b))))
print('resid median difference bootstrap CI',np.quantile(d,[.025,.975]))
for label,sub in [('all',z),('MPM',z[is_m]),('other',z[~is_m])]:
 for g in ['BUB1B','MAD2L1','TTK','AURKB','PLK1','core']:
  v=sub[['BUB1',g]].dropna()
  print(label,g,'n',len(v),'rho',round(spearmanr(v.BUB1,v[g]).statistic,3))
med=z.groupby('OncotreePrimaryDisease').BUB1.agg(['median','count'])
print('lineage medians n>=5',med[med['count']>=5].sort_values('median').round(3).to_string())
