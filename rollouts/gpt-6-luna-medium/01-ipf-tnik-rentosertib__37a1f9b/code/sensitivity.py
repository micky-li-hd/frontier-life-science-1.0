import pandas as pd,numpy as np
from scipy import stats
import statsmodels.formula.api as smf
d=pd.read_csv('analysis/tables/GSE32537.csv')
print('columns',list(d.columns))
# saved IPF only; group model uses separate rerun below
for formula in ['fvc ~ TNIK + age0 + C(gender) + C(smoke) + rin + ACTA2 + COL1A1 + COL3A1 + FN1 + POSTN']:
 d['fvc']=pd.to_numeric(d['fvc pre-bronchodilator % predicted'],errors='coerce')
 d['age0']=pd.to_numeric(d.age,errors='coerce'); d['rin']=pd.to_numeric(d.rin,errors='coerce'); d['smoke']=d['smoking status']
 m=smf.ols(formula,d).fit(cov_type='HC3')
 print('marker adjusted n beta CI p',m.nobs,m.params.TNIK,m.conf_int().loc['TNIK'].tolist(),m.pvalues.TNIK)
rng=np.random.default_rng(7)
v=d[['TNIK','fvc']].dropna().to_numpy()
r=[]
for _ in range(2000):
 a=v[rng.integers(len(v),size=len(v))]; r.append(stats.spearmanr(a[:,0],a[:,1]).statistic)
print('FVC rho bootstrap 95%',np.quantile(r,[.025,.975]))
import gzip
with gzip.open('analysis/raw/GSE1724.gz','rt') as h:
 for l in h:
  if l.startswith('!series_matrix_table_begin'):
   m=pd.read_csv(h,sep='\t',index_col=0,comment='!');break
a=np.log2(m.loc['32680_at'].to_numpy(dtype=float)); delta=a[1::2]-a[::2]
print('sign test',sum(delta<0),len(delta),stats.binomtest(sum(delta<0),len(delta),.5).pvalue)
print('baseline log2 control FASS IPF',a[::2].reshape(3,3).mean(axis=1))
print('IPF vs controls baseline Welch',stats.ttest_ind(a[::2][-3:],a[::2][:3],equal_var=False))
