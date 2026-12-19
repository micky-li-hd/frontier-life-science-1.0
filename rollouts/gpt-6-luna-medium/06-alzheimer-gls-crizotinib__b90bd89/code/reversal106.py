import gzip,csv,itertools
import numpy as np,pandas as pd
from scipy import stats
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
m,b=readgeo('data/raw/GSE106241.gz')
with gzip.open('data/raw/GPL24170.soft.gz','rt') as f:
 for l in f:
  if l.startswith('!platform_table_begin'):break
 ap=pd.read_csv(f,sep='\t',dtype=str,on_bad_lines='skip').set_index('ID')
with gzip.open('data/raw/GPL96.annot.gz','rt',errors='replace') as f:
 for l in f:
  if l.startswith('!platform_table_begin'):break
 a=pd.read_csv(f,sep='\t',dtype=str,low_memory=False,on_bad_lines='skip')
a=a[a['Gene ID'].fillna('').str.fullmatch(r'\d+') & a['Gene symbol'].fillna('').str.fullmatch(r'[A-Za-z0-9-]+')]
mapping=a[['Gene symbol','Gene ID']].drop_duplicates()
mapping=mapping[~mapping['Gene symbol'].duplicated(keep=False)].set_index('Gene symbol')['Gene ID']
ap=ap.loc[ap.index.intersection(b.index)].copy()
ap['gid']=ap.GeneSymbol.map(mapping)
ap=ap.dropna(subset=['gid'])
ap['median']=b.loc[ap.index].median(axis=1)
ap=ap.sort_values('median',ascending=False).drop_duplicates('gid')
b=np.log2(b.loc[ap.index].clip(lower=1));b.index=ap.gid.values
meta=pd.DataFrame(index=b.columns)
for arr in m['!Sample_characteristics_ch1']:
 k=arr[0].split(': ')[0].lower();meta[k]=[v.split(': ',1)[-1] for v in arr]
X=np.column_stack([np.ones(len(meta)),pd.to_numeric(meta['braak stage']),pd.to_numeric(meta.age),pd.to_numeric(meta['sex (1= female, 2= male)']),pd.to_numeric(meta['rna quality'])])
Y=b.values.T
inv=np.linalg.pinv(X);coef=inv@Y;resid=Y-X@coef
se=np.sqrt((resid**2).sum(axis=0)/(len(X)-X.shape[1])*(inv@inv.T)[1,1])
bt=pd.Series(coef[1]/se,index=b.index)
m,d=readgeo('data/raw/GSE189047.gz')
d.index=d.index.str.extract(r'^(\d+)_')[0].values
d=d.loc[~d.index.duplicated()]
ids=bt.index.intersection(d.index)
print('overlap',len(ids),'brain',b.shape,'drug',d.shape,'range',np.percentile(d.values,[0,25,50,75,99,100]))
print('sample titles',m['!Sample_title'][0])
print('GLS id 2744', 'present', '2744' in ids)
z=d.loc[ids].values
brain=bt.loc[ids].values
def contrast(z,ia,ib):
 a=z[:,ia]; b=z[:,ib]
 return (b.mean(axis=1)-a.mean(axis=1))/np.maximum(np.sqrt(a.var(axis=1,ddof=1)/len(ia)+b.var(axis=1,ddof=1)/len(ib)),1e-8)
for label,ia,ib in [('drug vs vehicle',list(range(4)),list(range(8,12))),('TGFb vs vehicle',list(range(4)),list(range(4,8))),('drug added to TGFb',list(range(4,8)),list(range(12,16)))]:
 t=contrast(z,ia,ib)
 rho=stats.spearmanr(brain,t).statistic
 pool=ia+ib; perms=[]
 for sel in itertools.combinations(pool,4):
  rest=[v for v in pool if v not in sel]
  perms.append(stats.spearmanr(brain,contrast(z,list(sel),rest)).statistic)
 p=np.mean(np.abs(perms)>=abs(rho)-1e-12)
 print(label,'rho',rho,'two-sided label permutation p',p,'null range',min(perms),max(perms))
 if '2744' in ids:
  i=ids.get_loc('2744'); print('GLS brain t',brain[i],'drug t',t[i],'group means',z[i,ia].mean(),z[i,ib].mean())
 pd.DataFrame({'gene_id':ids,'brain_braak_t':brain,'contrast_t':t}).to_csv('analysis/tables/independent_'+label.replace(' ','_')+'.csv',index=False)
