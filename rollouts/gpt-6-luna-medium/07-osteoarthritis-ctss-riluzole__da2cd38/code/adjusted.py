import pandas as pd,numpy as np
from scipy import stats
a=pd.read_csv('oa.gz',sep='\t',index_col=0).drop(columns=['Average OA','Max'])
b=pd.read_csv('normal.gz',sep='\t',index_col=0).drop(columns=['Average Normal','Max'])
y=np.r_[a.loc['CTSS'],b.loc['CTSS']]
oa=np.r_[np.ones(a.shape[1]),np.zeros(b.shape[1])]
co=np.r_[[float(c.startswith('OA_Cart')) for c in a.columns],[float(c.startswith('Normal_Cart')) for c in b.columns]]
pt=np.r_[a.loc['PTPRC'],b.loc['PTPRC']]
for label,X in [('disease only',np.c_[np.ones(len(y)),oa]),('cohort',np.c_[np.ones(len(y)),oa,co]),('cohort and PTPRC',np.c_[np.ones(len(y)),oa,co,pt])]:
 inv=np.linalg.inv(X.T@X);beta=inv@X.T@y;err=y-X@beta;h=np.sum((X@inv)*X,axis=1)
 cov=inv@(X.T@((err/(1-h))[:,None]**2*X))@inv
 se=np.sqrt(cov[1,1]); print(label,'OA coefficient',round(beta[1],3),'HC3 95% normal CI',np.round(beta[1]+np.array([-1,1])*1.96*se,3))
p=pd.read_csv('pseudobulk_cpm.csv',index_col=[0,1])
for gene in ['MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN']:
 rs=[]
 for d,q in p.groupby(level=0):
  if q.CTSS.nunique()>1 and q[gene].nunique()>1 and len(q)>=3:rs.append(stats.spearmanr(q.CTSS,q[gene]).statistic)
 rs=np.array(rs)
 rng=np.random.default_rng(2);boot=rng.choice(rs,(10000,len(rs))).mean(axis=1)
 print(gene,'donor rho',np.round(rs,2),'mean',round(rs.mean(),3),'bootstrap',np.quantile(boot,[.025,.975]).round(3))
