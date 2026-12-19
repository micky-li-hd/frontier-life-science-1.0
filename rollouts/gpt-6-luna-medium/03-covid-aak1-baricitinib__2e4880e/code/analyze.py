import gzip,csv,zlib,re
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
meta={}
for line in gzip.open('series.gz','rt'):
 if line.startswith(('!Sample_title\t','!Sample_geo_accession\t')):
  row=next(csv.reader([line],delimiter='\t'));meta[row[0]]=row[1:]
titles=meta['!Sample_title']; acc=meta['!Sample_geo_accession']
mapping={}
for title,a in zip(titles,acc):
 m=re.match(r'(COVID|NONCOVID)_(\d+)_(.*?)_(male|female|unknown)_(.*)',title)
 if not m: print('unparsed',title);continue
 group,num,age,sex,icu=m.groups()
 key=('C' if group=='COVID' else 'NC')+str(int(num))
 mapping[key]=dict(accession=a,title=title,case=int(group=='COVID'),age=pd.to_numeric(age.removesuffix('y'),errors='coerce'),sex=sex,icu=icu)
raw=zlib.decompressobj(31).decompress(open('tpm.gz.partial','rb').read()).decode().splitlines()
head=raw[0].split('\t')[1:]
row=next(l for l in raw if l.startswith('"AAK1"\t')).split('\t')[1:]
assert len(row)==len(head) and set(head)==set(mapping)
df=pd.DataFrame([dict(sample=k,tpm=float(v),**mapping[k]) for k,v in zip(head,row)])
df['logtpm']=np.log2(df.tpm+1)
df.to_csv('aak1_samples.tsv',sep='\t',index=False)
print('n',len(df),'missing age',df.age.isna().sum(),'sex',df.sex.value_counts().to_dict())
for g,d in df.groupby('case'):
 print('case',g,'n',len(d),'median TPM',d.tpm.median(),'IQR',d.tpm.quantile([.25,.75]).tolist())
a=df[df.case==1].logtpm.to_numpy(); b=df[df.case==0].logtpm.to_numpy()
print('mean log2(TPM+1) difference',a.mean()-b.mean(),'Welch',stats.ttest_ind(a,b,equal_var=False),'MW',stats.mannwhitneyu(a,b))
rng=np.random.default_rng(42)
boot=(rng.choice(a,(10000,len(a))).mean(axis=1)-rng.choice(b,(10000,len(b))).mean(axis=1))
print('bootstrap CI',np.quantile(boot,[.025,.975]))
obs=abs(a.mean()-b.mean()); pooled=np.r_[a,b]
perm=np.array([abs((p:=rng.permutation(pooled))[:len(a)].mean()-p[len(a):].mean()) for _ in range(20000)])
print('permutation p',(1+(perm>=obs).sum())/(len(perm)+1))
d=df[df.age.notna() & df.sex.isin(['male','female'])].copy()
X=sm.add_constant(pd.DataFrame({'case':d.case,'age':d.age,'male':(d.sex=='male').astype(int)}))
fit=sm.OLS(d.logtpm,X).fit(cov_type='HC3')
print('adjusted n',len(d),'case coef',fit.params['case'],'CI',fit.conf_int().loc['case'].tolist(),'p',fit.pvalues['case'])
