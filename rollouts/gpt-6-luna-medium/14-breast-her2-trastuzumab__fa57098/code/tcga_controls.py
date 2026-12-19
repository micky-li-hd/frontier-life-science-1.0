import pandas as pd,numpy as np
from scipy import stats
x=pd.read_csv('analysis/tables/tcga.csv',index_col=0)
print('patients',len(x),len(set(i[:12] for i in x.index)))
a=x[['ERBB2_gistic','ERBB2_rna_seq_v2_mrna']].dropna()
hi=a[a.iloc[:,0]==2].iloc[:,1].values
lo=a[a.iloc[:,0]==0].iloc[:,1].values
rng=np.random.default_rng(42)
boot=np.array([np.log2(np.median(rng.choice(hi,len(hi)))/np.median(rng.choice(lo,len(lo)))) for _ in range(2000)])
print('RNA high/neutral median log2 ratio',np.log2(np.median(hi)/np.median(lo)),'bootstrap CI',np.quantile(boot,[.025,.975]))
b=x[['ERBB2_gistic','ERBB2_rppa']].dropna()
print('protein high neutral median difference',b[b.iloc[:,0]==2].iloc[:,1].median()-b[b.iloc[:,0]==0].iloc[:,1].median())
for g in ['GRB7','STARD3']:
 z=x[['ERBB2_gistic',g+'_gistic']].dropna()
 print('coamplification',g,pd.crosstab(z.iloc[:,0]==2,z.iloc[:,1]==2).to_dict())
