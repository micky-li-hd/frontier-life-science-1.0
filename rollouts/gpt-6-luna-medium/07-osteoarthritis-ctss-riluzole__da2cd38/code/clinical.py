import re,pandas as pd,numpy as np
a=pd.read_csv('oa.gz',sep='\t',index_col=0).drop(columns=['Average OA','Max'])
b=pd.read_csv('normal.gz',sep='\t',index_col=0).drop(columns=['Average Normal','Max'])
meta={}
for l in open('bulk_metadata.txt'):
 t=re.search(r'!Sample_title = ([^|]+)',l);age=re.search(r'!Sample_characteristics_ch1 = age: (\d+)',l,re.I);sex=re.search(r'!Sample_characteristics_ch1 = Sex: (\w+)',l,re.I)
 if t and age and sex:meta[t.group(1).strip()]=(int(age.group(1)),sex.group(1))
cols=list(a.columns)+list(b.columns)
print('matched',sum(c in meta for c in cols),'of',len(cols))
assert all(c in meta for c in cols)
age=np.array([meta[c][0] for c in cols]);female=np.array([meta[c][1]=='F' for c in cols],float)
oa=np.r_[np.ones(a.shape[1]),np.zeros(b.shape[1])]
co=np.array([float(c.startswith(('OA_Cart','Normal_Cart'))) for c in cols])
pt=np.r_[a.loc['PTPRC'],b.loc['PTPRC']]
y=np.r_[a.loc['CTSS'],b.loc['CTSS']]
for label,mask in [('OA',oa==1),('normal',oa==0)]:
 print(label,'age mean range',round(age[mask].mean(),1),(age[mask].min(),age[mask].max()),'female',int(female[mask].sum()))
for label,X in [('age sex cohort',np.c_[np.ones(len(y)),oa,age,female,co]),('age sex cohort PTPRC',np.c_[np.ones(len(y)),oa,age,female,co,pt])]:
 inv=np.linalg.inv(X.T@X);beta=inv@X.T@y;err=y-X@beta;h=np.sum((X@inv)*X,axis=1)
 cov=inv@(X.T@((err/(1-h))[:,None]**2*X))@inv
 print(label,'OA beta',round(beta[1],3),'HC3 CI',np.round(beta[1]+np.array([-1,1])*1.96*np.sqrt(cov[1,1]),3))
