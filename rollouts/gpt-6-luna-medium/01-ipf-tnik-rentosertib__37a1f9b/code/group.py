import pandas as pd,numpy as np
from scipy import stats
import statsmodels.formula.api as smf
for series in ['GSE53845','GSE32537']:
 d=pd.read_csv('analysis/tables/'+series+'_all.csv')
 x=d.loc[d.case==1,'TNIK']; y=d.loc[d.case==0,'TNIK']
 t=stats.ttest_ind(x,y,equal_var=False)
 print(series,'difference',x.mean()-y.mean(),'Welch CI',t.confidence_interval(), 'p',t.pvalue)
 if series=='GSE32537':
  d['age']=pd.to_numeric(d.age,errors='coerce');d['rin']=pd.to_numeric(d.rin,errors='coerce');d['smoke']=d['smoking status']
  m=smf.ols('TNIK ~ case + age + C(gender) + C(smoke) + rin',d).fit(cov_type='HC3')
  print('adjusted',m.nobs,m.params['case'],m.conf_int().loc['case'].tolist(),m.pvalues['case'])
  print(pd.crosstab(d.case,d.repository))
