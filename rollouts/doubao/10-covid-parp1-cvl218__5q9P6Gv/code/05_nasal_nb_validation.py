from pathlib import Path
import json,warnings
import numpy as np,pandas as pd
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings('ignore')
ROOT=Path('/app'); OUT=ROOT/'analysis/tables'
counts=pd.read_csv(ROOT/'data/raw/GSE152075/counts_filtered.csv.gz',index_col=0)
meta=pd.read_csv(ROOT/'data/raw/GSE152075/metadata.csv').set_index('sample')
samples=meta[meta.batch.isin(['C','R','T'])].index.intersection(counts.columns)
md=meta.loc[samples,['batch','positivity']].copy()
cd=counts[samples].T.astype(int)
print('samples',len(samples),md.positivity.value_counts().to_dict(),md.batch.value_counts().to_dict(),flush=True)
dds=DeseqDataSet(counts=cd,metadata=md,design_factors=['batch','positivity'],ref_level=['positivity','neg'],refit_cooks=True,n_cpus=4)
dds.deseq2()
ds=DeseqStats(dds,contrast=('positivity','pos','neg'),n_cpus=4)
ds.summary()
res=ds.results_df; res.index.name='gene'; res.to_csv(OUT/'GSE152075_overlap_CRT_DESeq2.csv')
print('PARP1 DESeq2',res.loc['PARP1'].to_dict(),flush=True)

# Alternative normalizations and HC3 linear models on log2(normalized count + 1).
def fit_hc3(y,X,term_index):
 n,p=X.shape; inv=np.linalg.pinv(X.T@X); beta=inv@X.T@y; e=y-X@beta
 h=np.einsum('ij,jk,ik->i',X,inv,X)
 u=e/(1-h)
 cov=inv@(X.T@(X*(u*u)[:,None]))@inv
 se=np.sqrt(np.diag(cov)); k=term_index
 return {'effect':float(beta[k]),'se':float(se[k]),'p':float(2*stats.norm.sf(abs(beta[k]/se[k]))),'ci_low':float(beta[k]-1.96*se[k]),'ci_high':float(beta[k]+1.96*se[k])}
X=pd.DataFrame({'intercept':np.ones(len(samples))},index=samples)
for b in ['R','T']: X['batch_'+b]=(md.batch==b).astype(float)
X['pos']=(md.positivity=='pos').astype(float)
results={}
for method in ['library_size_CPM','upper_quartile_nonzero']:
 if method=='library_size_CPM': sf=counts[samples].sum(axis=0)/1e6
 else:
  sf=counts[samples].apply(lambda col: np.quantile(col[col>0],.75) if (col>0).any() else np.nan)
  sf=sf/np.exp(np.log(sf).mean())
 norm=counts[samples].div(sf,axis=1)
 y=np.log2(norm.loc['PARP1']+1)
 results[method]=fit_hc3(y.loc[samples].to_numpy(),X.to_numpy(),3)
 print(method,results[method],flush=True)
results['deseq2_PARP1']={k:(None if pd.isna(v) else float(v)) for k,v in res.loc['PARP1'].items()}
results['n']=len(samples)
(ROOT/'analysis/logs/GSE152075_nb_validation.json').write_text(json.dumps(results,indent=2))
