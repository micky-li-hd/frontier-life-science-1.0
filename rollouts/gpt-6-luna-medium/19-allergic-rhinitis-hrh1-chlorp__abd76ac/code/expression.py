import gzip, csv, itertools, numpy as np, pandas as pd
from scipy import stats
from pathlib import Path
s=gzip.open('/app/data/raw/GSE43523.gz','rt').read().splitlines()
a=next(i for i,x in enumerate(s) if x.startswith('!series_matrix_table_begin'))
b=next(i for i,x in enumerate(s) if x.startswith('!series_matrix_table_end'))
rows=list(csv.reader(s[a+1:b],delimiter='\t'))
df=pd.DataFrame(rows[1:],columns=rows[0]).set_index('ID_REF').astype(float)
lines=Path('/app/data/raw/gpl.txt').read_text().splitlines()
mapping={}
for l in lines:
 p=l.split('\t')
 if len(p)>10 and p[0].startswith('ILMN_') and p[1]=='Homo sapiens':
  mapping[p[0]]=p[5]
genes=['HRH1','HRH2','HRH3','HRH4','PECAM1','VWF','KDR','CLDN5','TUBB3','SCN9A','TRPV1','CALCA','TPSAB1','TPSB2','KIT','HDC','EPCAM','ACTB','GAPDH']
titles=next(x for x in s if x.startswith('!Sample_title'))
titles=list(csv.reader([titles],delimiter='\t'))[0][1:]
case=np.array(['seasonal allergic' in t for t in titles])
print('samples',len(case),'cases',case.sum(),'controls',(~case).sum(),'matrix',df.shape)
out=[]
for g in genes:
 ids=[i for i in df.index if mapping.get(i)==g]
 if not ids:
  print(g,'no mapped probe');continue
 # median across probes per sample
 v=df.loc[ids].median(axis=0).to_numpy()
 diff=v[case].mean()-v[~case].mean()
 n=len(v); k=case.sum()
 perm=np.array([v[list(ix)].mean()-np.delete(v,list(ix)).mean() for ix in itertools.combinations(range(n),k)])
 p=(np.abs(perm)>=abs(diff)-1e-10).mean()
 out.append([g,','.join(ids),v[~case].mean(),v[case].mean(),diff,p])
 print(g,'probes',len(ids),'control %.3f case %.3f delta %.3f exact_p %.4f'%(v[~case].mean(),v[case].mean(),diff,p))
pd.DataFrame(out,columns=['gene','probes','control_mean','case_mean','difference','unadjusted_permutation_p']).to_csv('/app/analysis/tables/expression.csv',index=False)
