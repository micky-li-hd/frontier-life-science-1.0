import gzip,csv,zlib,io
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from pathlib import Path
base=Path('analysis/raw')
genes=['TNIK','ACTA2','COL1A1','COL3A1','FN1','POSTN']
for series,platform in [('GSE53845','GPL6480'),('GSE32537','GPL6244')]:
 ann='GPL6480.gz' if platform=='GPL6480' else 'GPL6244.annot.gz'
 s=zlib.decompressobj(31).decompress((base/ann).read_bytes()).decode(errors='replace')
 lines=s.splitlines()
 if platform=='GPL6480':
  start=lines.index('!platform_table_begin')+1
  tab=csv.DictReader(lines[start:],delimiter='\t')
  mapping={g:[] for g in genes}
  for row in tab:
   if row.get('GENE_SYMBOL') in mapping: mapping[row['GENE_SYMBOL']].append(row['ID'])
 else:
  mapping={g:[] for g in genes}
  for l in lines:
   a=l.split('\t')
   if len(a)>3 and a[2] in mapping and a[0].isdigit(): mapping[a[2]].append(a[0])
 meta={}
 with gzip.open(base/(series+'.gz'),'rt') as h:
  for l in h:
   if l.startswith('!Sample_'):
    a=next(csv.reader([l],delimiter='\t'))
    if a[0].startswith('!Sample_characteristics'):
     key=a[1].split(':',1)[0].lower()
     meta[key]=[v.split(':',1)[1].strip() if ':' in v else '' for v in a[1:]]
    if a[0]=='!Sample_geo_accession': meta['id']=a[1:]
   if l.startswith('!series_matrix_table_begin'):
    mat=pd.read_csv(h,sep='\t',index_col=0,quotechar='"',comment='!',low_memory=False); break
 n=len(meta['id']); meta={k:(v+['']*n)[:n] for k,v in meta.items()}; df=pd.DataFrame(meta)
 mat.index=mat.index.astype(str)
 assert list(mat.columns)==list(df.id)
 print('\n',series,'probes', {g:len(p) for g,p in mapping.items()})
 for g,probes in mapping.items():
  p=[x for x in probes if x in mat.index]
  if p: df[g]=mat.loc[p].apply(pd.to_numeric,errors='coerce').median(axis=0).values
 diag='diagnosis' if series=='GSE53845' else 'final diagnosis'
 ipf='IPF' if series=='GSE53845' else 'IPF/UIP'
 d=df[df[diag].isin([ipf,'control'])].copy()
 d['case']=(d[diag]==ipf).astype(int)
 print('n',d['case'].value_counts().to_dict())
 d.to_csv('analysis/tables/'+series+'_all.csv',index=False)
 for g in genes:
  if g not in d: continue
  x=d.loc[d.case==1,g]; y=d.loc[d.case==0,g]
  print(g,'means',round(x.mean(),4),round(y.mean(),4),'diff',round(x.mean()-y.mean(),4),'Welch p',round(stats.ttest_ind(x,y,equal_var=False,nan_policy='omit').pvalue,6))
 if series=='GSE32537':
  d=d[d.case==1].copy()
  for key in ['fvc pre-bronchodilator % predicted','dlco % predicted',"st. george's total score",'age','rin']:
   d[key]=pd.to_numeric(d[key],errors='coerce')
  d['fvc']=d['fvc pre-bronchodilator % predicted']; d['age0']=d.age
  for key in ['fvc','dlco % predicted',"st. george's total score"]:
   v=d[['TNIK',key]].dropna()
   print('severity',key,'n',len(v),'rho,p',stats.spearmanr(v.TNIK,v[key]))
  m=smf.ols('fvc ~ TNIK + age0 + C(gender) + C(Q("smoking status")) + rin',data=d).fit(cov_type='HC3')
  print('adjusted FVC n',m.nobs,'TNIK beta CI p',m.params['TNIK'],m.conf_int().loc['TNIK'].tolist(),m.pvalues['TNIK'])
  for g in genes[1:]:
   v=d[['TNIK',g]].dropna()
   print('IPF bulk correlation',g,len(v),stats.spearmanr(v.TNIK,v[g]))
  d.to_csv('analysis/tables/'+series+'.csv',index=False)
 else: d.to_csv('analysis/tables/'+series+'.csv',index=False)
