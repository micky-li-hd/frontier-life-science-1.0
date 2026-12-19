from pathlib import Path
import re
import numpy as np,pandas as pd
from scipy import stats
ROOT=Path('/app'); OUT=ROOT/'analysis/tables'
m=pd.read_csv(ROOT/'data/raw/GSE157103/GSE157103_metadata.csv',index_col=0)
m['sid']=m.title.map(lambda t:('C' if t.startswith('COVID') else 'NC')+str(int(re.match(r'^(?:COVID|NONCOVID)_(\d+)',t).group(1))))
m=m.set_index('sid'); m['covid']=(m['disease state:ch1']=='COVID-19').astype(int);m['male']=m['Sex:ch1'].map({'male':1,'female':0});m['age']=pd.to_numeric(m['age (years):ch1'],errors='coerce')
t=pd.read_csv(ROOT/'data/raw/GSE157103/GSE157103_genes.tpm.tsv',sep='\t',index_col=0)
log=np.log2(t+1); z=log.sub(log.mean(axis=1),axis=0).div(log.std(axis=1).replace(0,np.nan),axis=0)
markers={'neutrophil':['FCGR3B','CSF3R','CXCR2','S100A8','S100A9','S100A12','MMP8','MMP9','LCN2','CEACAM8','DEFA4','ELANE','MPO','AZU1','PRTN3'],'monocyte':['CD14','VCAN','FCN1','CTSS','CD68','CSF1R','TYROBP','FCGR1A'],'tnk':['CD3D','CD3E','CD3G','CD8A','NKG7','GNLY','KLRD1','IL7R'],'bcell':['CD19','MS4A1','CD79A','CD79B']}
for name,genes in markers.items(): m['cell_'+name]=z.loc[[g for g in genes if g in z.index]].mean(axis=0)
mods=pd.read_csv(OUT/'GSE157103_module_scores.csv',index_col=0)
features={'IL6':'gene:IL6','TNF':'gene:TNF','CCL4':'gene:CCL4','CXCL10':'gene:CXCL10','CASP3':'gene:CASP3','PGAM5':'gene:PGAM5','inflammatory_module':'module:inflammatory_NFkB_cytokine','apoptosis_module':'module:apoptosis','interferon_module':'module:interferon_antiviral'}
rows=[]
for subset in ['covid','noncovid']:
 df=m[m.covid==1] if subset=='covid' else m[m.covid==0]
 for feature,kind in features.items():
  if kind.startswith('gene:'): y=log.loc[kind.split(':')[1]]
  else: y=mods[kind.split(':')[1]]
  d=df.copy(); d['x']=log.loc['PARP1']; d['y']=y
  rho,p=stats.spearmanr(d.x,d.y)
  covars=['age','male','cell_neutrophil','cell_monocyte','cell_tnk','cell_bcell']
  dd=d[['x','y']+covars].dropna()
  C=np.column_stack([np.ones(len(dd))]+[dd[c].to_numpy() for c in covars])
  def rank_resid(v):
   r=stats.rankdata(v); return r-C@np.linalg.pinv(C.T@C)@C.T@r
  rx=rank_resid(dd.x); ry=rank_resid(dd.y)
  pr=np.corrcoef(rx,ry)[0,1]; n=len(dd); k=C.shape[1]-1; dfree=n-k-2
  pp=2*stats.t.sf(abs(pr*np.sqrt(dfree/max(1e-12,1-pr*pr))),dfree)
  rows.append({'subset':subset,'feature':feature,'n_unadjusted':len(d),'rho':rho,'p_unadjusted':p,'n_adjusted':n,'partial_rho':pr,'p_partial':pp,'df_partial':dfree})
out=pd.DataFrame(rows); out.to_csv(OUT/'PARP1_inflammation_partial_rank_correlations.csv',index=False)
print(out.to_string(index=False))
