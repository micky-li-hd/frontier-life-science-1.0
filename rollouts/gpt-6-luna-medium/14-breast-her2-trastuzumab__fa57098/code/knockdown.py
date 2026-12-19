import pandas as pd,numpy as np,glob
from scipy import stats
from itertools import combinations
files=sorted(glob.glob('data/raw/GSM14669*_mRNA_FPKM.txt.gz'))
v=[]
for f in files:
 d=pd.read_csv(f,sep='\t',index_col=0).iloc[:,0];v.append(d)
x=pd.concat(v,axis=1);x.columns=[f.split('/')[-1].split('_')[1] for f in files]
print('samples',x.columns.tolist(),'shape',x.shape)
log=np.log2(x+1)
lf=log.iloc[:,3:].mean(axis=1)-log.iloc[:,:3].mean(axis=1)
res=pd.DataFrame({'log2FC_pseudocount1':lf})
res.to_csv('analysis/tables/knockdown.csv')
markers=['MKI67','PCNA','MCM2','MCM3','MCM4','MCM5','MCM6','MCM7','CCNB1','CDK1','CDC20','BIRC5']
for g in ['ERBB2','ERBB3','EGFR']+markers:
 if g in x: pass
 if g in x.index:print(g,'FPKM',np.round(x.loc[g].values,2),'log2FC',round(lf[g],3))
z=log.loc[markers].mean(axis=0).values
obs=z[3:].mean()-z[:3].mean()
perm=[]
for idx in combinations(range(6),3):
 mask=np.zeros(6,bool);mask[list(idx)]=True
 perm.append(z[mask].mean()-z[~mask].mean())
print('marker module log2 difference',obs,'exact two-sided label permutation',np.mean(np.abs(perm)>=abs(obs)-1e-12),'n permutations',len(perm))
print('ERBB2 mean log difference',lf['ERBB2'])
