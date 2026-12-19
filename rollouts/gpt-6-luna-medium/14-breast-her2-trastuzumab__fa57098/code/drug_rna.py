import pandas as pd,numpy as np
from scipy import stats
from itertools import combinations
x=pd.read_excel('data/raw/counts.xlsx')
cols=[c for c in x if c.startswith(('Con','Her','Bios'))]
print('columns',cols)
c=x[cols].astype(float)
ok=(c>0).all(axis=1)
gm=np.exp(np.log(c.loc[ok]).mean(axis=1))
sf=c.loc[ok].div(gm,axis=0).median(axis=0)
z=np.log2(c.div(sf,axis=1)+1)
z.index=x.SYMBOL
print('size factors',sf.round(3).to_dict(),'genes for factors',ok.sum())
res=pd.DataFrame(index=z.index)
for prefix in ['Her','Bios']:
 a=z[[k for k in cols if k.startswith(prefix)]]
 b=z[[k for k in cols if k.startswith('Con')]]
 res[prefix+'_log2diff']=a.mean(axis=1)-b.mean(axis=1)
 p=stats.ttest_ind(a.values,b.values,axis=1,equal_var=False).pvalue
 p=np.nan_to_num(p,nan=1.0)
 res[prefix+'_q']=stats.false_discovery_control(p)
 print(prefix,'BH < .05',int((res[prefix+'_q']<.05).sum()))
print(res.loc[['ERBB2','ERBB3','EGFR','MKI67','PCNA','MCM2','CCNB1','CDK1','CDC20','BIRC5']].round(4).to_string())
print('whole transcriptome effect correlation',stats.spearmanr(res.Her_log2diff,res.Bios_log2diff))
markers=['MKI67','PCNA','MCM2','MCM3','MCM4','MCM5','MCM6','MCM7','CCNB1','CDK1','CDC20','BIRC5']
v=z.loc[markers].mean(axis=0)
a=v[[k for k in cols if k.startswith('Her')]].values
b=v[[k for k in cols if k.startswith('Con')]].values
obs=a.mean()-b.mean()
pool=np.r_[b,a]
perms=[]
for ix in combinations(range(16),8):
 mask=np.zeros(16,bool);mask[list(ix)]=True
 perms.append(pool[mask].mean()-pool[~mask].mean())
print('marker Her vs control',obs,'exact permutation p',np.mean(np.abs(perms)>=abs(obs)-1e-12),'Bios vs control',v.filter(regex='^Bios').mean()-b.mean())
res.to_csv('analysis/tables/drug_rna.csv')
