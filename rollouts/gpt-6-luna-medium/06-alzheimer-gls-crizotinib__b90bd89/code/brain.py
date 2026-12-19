import gzip,csv,io
import pandas as pd,numpy as np
from scipy import stats
import statsmodels.formula.api as smf
def readgeo(path):
 meta={}; rows=[]; table=False
 with gzip.open(path,'rt',errors='replace') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'): table=True; continue
   if l.startswith('!series_matrix_table_end'): break
   if table: rows.append(next(csv.reader([l],delimiter='\t')))
   elif l.startswith('!Sample_'):
    a=next(csv.reader([l],delimiter='\t')); meta.setdefault(a[0],[]).append(a[1:])
 return meta,pd.DataFrame(rows[1:],columns=rows[0]).set_index('ID_REF').astype(float)
m,x=readgeo('data/raw/GSE1297.gz')
with gzip.open('data/raw/GPL96.annot.gz','rt',errors='replace') as f:
 for l in f:
  if l.startswith('!platform_table_begin'): break
 ann=pd.read_csv(f,sep='\t',dtype=str,low_memory=False,on_bad_lines='skip')
ann=ann.set_index('ID')
print('matrix',x.shape,'annotation',ann.shape)
print('GLS probes',ann[ann['Gene symbol'].fillna('').str.split('///').apply(lambda a:'GLS' in a)][['Gene symbol','Gene title']].to_string())
chars=m['!Sample_characteristics_ch1']
d=pd.DataFrame(index=x.columns)
for a in chars:
 if a and ': ' in a[0]:
  key=a[0].split(': ')[0].lower(); d[key]=[v.split(': ',1)[-1] for v in a]
for c in ['braak','age','pmi','nft','mmse']: d[c]=pd.to_numeric(d[c])
print('groups',d.group.value_counts().to_dict(),'braak',d.braak.value_counts().sort_index().to_dict())
genes=['GLS','GLS2','GFAP','SLC1A2','SLC1A3','ALDH1L1','AQP4','SYN1','RBFOX3','GLUL','VIM']
for gene in genes:
 ids=ann.index[ann['Gene symbol'].fillna('').str.split('///').apply(lambda a:gene in a)].intersection(x.index)
 if len(ids)==0: print(gene,'missing'); continue
 print('\n',gene,'probes',list(ids))
 for p in ids:
  y=np.log2(x.loc[p].clip(lower=1))
  print(p,'median',round(y.median(),3),'rho braak',tuple(round(v,4) for v in stats.spearmanr(y,d.braak)))
 p=x.loc[ids].median(axis=1).idxmax()
 d[gene]=np.log2(x.loc[p].clip(lower=1))
 if gene=='GLS': print('selected highest median',p)
print('\nGLS by group',d.groupby('group').GLS.agg(['count','mean','std']).to_string())
for formula in ['GLS ~ braak','GLS ~ braak + age + C(sex) + pmi','GLS ~ nft + age + C(sex) + pmi','GLS ~ braak + age + C(sex) + pmi + GFAP']:
 fit=smf.ols(formula,d).fit(cov_type='HC3')
 print(formula, 'coef',fit.params.to_dict(),'CI',fit.conf_int().loc[formula.split('~')[1].strip().split()[0]].tolist(),'p',fit.pvalues.to_dict())
for g in genes[1:]:
 if g in d:
  print('GLS correlation',g,tuple(round(v,4) for v in stats.spearmanr(d.GLS,d[g])))
d.to_csv('analysis/tables/brain_samples.csv')
