import pandas as pd,numpy as np,statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
d=pd.read_csv('/app/analysis/tables/tcga_join.csv',index_col=0)
d=d[d.group!='other BRAF'].copy()
d['mut']=(d.group=='V600E').astype(int)
d['sampletype'] = d.index.str.split('-').str[-1].str[:2]
print('sample types',pd.crosstab(d.sampletype,d.group).to_string())
print('duplicate patients',d.index.str[:12].duplicated().sum())
d['patient']=d.index.str[:12]
d=d.sort_index().drop_duplicates('patient',keep='first')
print('deduplicated n',len(d))
ps=[]; results=[]
for gene in ['DUSP6','SPRY2','ETV4','ETV5','FOS','DUSP4','RPLP0','GAPDH']:
 d['y']=np.log2(1+d[gene])
 fit=smf.ols('y ~ mut + C(sampletype)',data=d).fit(cov_type='HC3')
 ci=fit.conf_int().loc['mut']
 results.append((gene,round(fit.params['mut'],3),round(ci.iloc[0],3),round(ci.iloc[1],3)))
 ps.append(fit.pvalues['mut'])
for r,p,q in zip(results,ps,multipletests(ps,method='fdr_bh')[1]):print(r,'p',p,'q',q)
