import gzip,csv
import numpy as np,pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
rows=list(csv.reader(gzip.open('data/raw/GSE157103.txt.gz','rt'),delimiter='\t'))
desc=next(r[1:] for r in rows if r and r[0]=='!Sample_description')
chars=[r[1:] for r in rows if r and r[0]=='!Sample_characteristics_ch1']
meta=pd.DataFrame(index=desc)
for r in chars:
 k=r[0].split(': ',1)[0]
 meta[k]=[x.partition(': ')[2] for x in r]
x=pd.read_csv('data/raw/genes.tpm.tsv.gz',sep='\t',index_col=0)
print('expression shape',x.shape,'duplicate symbols',x.index.duplicated().sum())
assert set(x.columns)==set(meta.index)
x=np.log2(1+x.groupby(level=0).mean()).T
m=meta.loc[x.index].copy()
m['covid']=(m['disease state']=='COVID-19').astype(int)
m['icu']=(m['icu']=='yes').astype(int)
m['male']=(m['Sex']=='male').astype(int)
m['age']=pd.to_numeric(m['age (years)'],errors='coerce')
print('group counts',pd.crosstab(m.covid,m.icu).to_string(),'missing age',m.age.isna().sum())
sets={'interferon':['ISG15','IFIT1','IFIT2','IFIT3','MX1','OAS1','OAS2','IFI44L'],
'inflammation':['IL1B','IL6','TNF','NFKBIA','CXCL8','S100A8','S100A9'],
'death_related':['CASP3','CASP7','CASP8','BAX','BCL2','AIFM1'],
'neutrophil':['FCGR3B','CSF3R','CEACAM8','S100A8','S100A9'],
'lymphocyte':['CD3D','CD3E','CD79A','MS4A1']}
z=(x-x.mean())/x.std().replace(0,np.nan)
for k,genes in sets.items():
 present=[g for g in genes if g in z]
 print(k,'available',present)
 x[k]=z[present].mean(axis=1)
genes=['PARP1','PARG','PARP9','PARP14','AIFM1','CASP3','CASP7','BAX','BCL2']
results=[]
def fit(label,y,pred,sub,adjust):
 d=pd.concat([y.rename('y'),pred.rename('effect'),m[adjust] if all(a in m for a in adjust) else pd.DataFrame(index=m.index)],axis=1).loc[sub].dropna()
 X=sm.add_constant(d[['effect']+adjust],has_constant='add')
 f=sm.OLS(d.y,X).fit(cov_type='HC3')
 ci=f.conf_int().loc['effect']
 results.append([label,len(d),f.params['effect'],ci.iloc[0],ci.iloc[1],f.pvalues['effect']])
for name in genes+['interferon','inflammation','death_related']:
 fit('COVID vs nonCOVID '+name,x[name],m.covid,m.index,['age','male'])
 fit('ICU within COVID '+name,x[name],m.icu,m.index[m.covid==1],['age','male'])
for name in ['interferon','inflammation','death_related']:
 fit('PARP1 association '+name,x[name],x.PARP1,m.index[m.covid==1],['age','male','icu'])
r=pd.DataFrame(results,columns=['contrast','n','beta','lo95','hi95','p'])
r['q_BH_all']=multipletests(r.p,method='fdr_bh')[1]
r.to_csv('analysis/tables/associations.csv',index=False)
print(r.round(4).to_string(index=False))
# Sensitivity to leukocyte composition proxies for PARP1 and pathway associations
for name in ['interferon','inflammation','death_related']:
 d=pd.concat([x[[name,'PARP1','neutrophil','lymphocyte']],m[['age','male','icu','covid']]],axis=1).query('covid == 1').dropna()
 f=sm.OLS(d[name],sm.add_constant(d[['PARP1','neutrophil','lymphocyte','age','male','icu']])).fit(cov_type='HC3')
 print('composition sensitivity',name,'n',len(d),'beta',round(f.params.PARP1,4),'CI',f.conf_int().loc['PARP1'].round(4).tolist(),'p',round(f.pvalues.PARP1,4))
extra=[]
for contrast,sub,pred in [('COVID',m.index,m.covid),('ICU in COVID',m.index[m.covid==1],m.icu)]:
 d=pd.concat([x[['PARP1','neutrophil','lymphocyte']],m[['age','male'] ],pred.rename('effect')],axis=1).loc[sub].dropna()
 f=sm.OLS(d.PARP1,sm.add_constant(d[['effect','age','male','neutrophil','lymphocyte']])).fit(cov_type='HC3')
 print('composition adjusted',contrast,'n',len(d),'beta',round(f.params.effect,4),'CI',f.conf_int().loc['effect'].round(4).tolist(),'p',f.pvalues.effect)
crp=pd.to_numeric(m['crp (mg/l)'],errors='coerce')
for outcome in ['CRP','ventilation']:
 y=np.log1p(crp) if outcome=='CRP' else (m['mechanical ventilation']=='yes').astype(float)
 fit('PARP1 association '+outcome,y,x.PARP1,m.index[m.covid==1],['age','male','icu'])
print('additional exploratory associations')
print(pd.DataFrame(results[-2:],columns=['contrast','n','beta','lo95','hi95','p']).round(5).to_string(index=False))
