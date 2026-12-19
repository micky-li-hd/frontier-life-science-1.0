from geoutil import *
import statsmodels.formula.api as smf
m,x=readgeo('data/raw/GSE106241.gz')
with gzip.open('data/raw/GPL24170.soft.gz','rt') as f:
 for l in f:
  if l.startswith('!platform_table_begin'):break
 a=pd.read_csv(f,sep='\t',dtype=str,on_bad_lines='skip').set_index('ID')
a=a.loc[a.index.intersection(x.index)]
d=pd.DataFrame(index=x.columns)
for arr in m['!Sample_characteristics_ch1']:
 k=arr[0].split(': ')[0];d[k]=[v.split(': ',1)[-1] for v in arr]
d=d.rename(columns={'braak stage':'braak','sex (1= female, 2= male)':'sex'})
for k in ['braak','age','sex','rna quality']:d[k]=pd.to_numeric(d[k],errors='coerce')
print('shape',x.shape,'stage',d.braak.value_counts().sort_index().to_dict())
for gene in ['GLS','GLS2','GFAP','SLC1A2','SLC1A3','ALDH1L1','AQP4','SYN1']:
 ids=a.index[a.GeneSymbol==gene];print(gene,'probes',list(ids))
 for p in ids:
  y=np.log2(x.loc[p].clip(lower=1))
  print(p,'median',round(y.median(),2),'rho',round(stats.spearmanr(y,d.braak).statistic,4),'p',round(stats.spearmanr(y,d.braak).pvalue,5))
 if len(ids):
  p=x.loc[ids].median(axis=1).idxmax();d[gene]=np.log2(x.loc[p].clip(lower=1))
  print('selected',p)
for formula in ['GLS ~ braak','GLS ~ braak + age + C(sex) + Q("rna quality")']:
 fit=smf.ols(formula,d).fit(cov_type='HC3')
 print(formula,'n',fit.nobs,'braak',fit.params['braak'],'CI',fit.conf_int().loc['braak'].tolist(),'p',fit.pvalues['braak'])
for g in ['GFAP','SLC1A2','SLC1A3','ALDH1L1','AQP4','SYN1']:
 print('GLS correlation',g,stats.spearmanr(d.GLS,d[g]))
d.to_csv('analysis/tables/brain106_samples.csv')
