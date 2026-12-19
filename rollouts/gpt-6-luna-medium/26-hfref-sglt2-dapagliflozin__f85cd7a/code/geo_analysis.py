import gzip,csv,io
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
import statsmodels.formula.api as smf
lines=gzip.open('/app/analysis/geo.gz','rt').read().splitlines()
meta=[l.split('\t')[1:] for l in lines if l.startswith('!Sample_title')][0]
meta=[x.strip('"') for x in meta]
chars=[[x.strip('"') for x in l.split('\t')[1:]] for l in lines if l.startswith('!Sample_characteristics_ch1')]
age=[x for row in chars for x in row if x.startswith('age:')]
sex=[x for row in chars for x in row if x.startswith('Sex:')]
md=pd.DataFrame({'sample':meta,'age':[int(x.split(':')[1]) for x in age],'sex':[x.split(':')[1].strip() for x in sex]})
d=pd.read_csv('/app/analysis/rpkm.gz',sep='\t')
print('matrix',d.shape,'metadata',md.shape,'unique names',md['sample'].nunique())
print('genes',d[d.Common_name.isin(['SLC5A2','SLC5A1','NPPA','NPPB','TNNT2'])][['Gene','Common_name']].to_string(index=False))
for gene in ['SLC5A2','SLC5A1','NPPA','NPPB','TNNT2']:
 sub=d[d.Common_name==gene]
 for _,r in sub.iterrows():
  v=pd.DataFrame({'sample':d.columns[2:],'rpkm':r.iloc[2:].astype(float).values}).merge(md,on='sample',validate='one_to_one')
  v['group']=v['sample'].str.extract('^(NF|DCM|ICM)')
  print(gene,'groups',[(k,len(g),round(g.rpkm.median(),5),int((g.rpkm==0).sum())) for k,g in v.groupby('group')])
  v['log']=np.log2(v.rpkm+1)
  fit=smf.ols('Q("log") ~ C(group, Treatment(reference="NF")) + age + C(sex)',data=v).fit(cov_type='HC3')
  for k in fit.params.index:
   if 'group' in k:print(k,round(fit.params[k],4),list(np.round(fit.conf_int().loc[k],4)),round(fit.pvalues[k],5))
