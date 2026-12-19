from pathlib import Path
import json, hashlib, re
import numpy as np, pandas as pd
from scipy import stats

ROOT=Path('/app'); OUT=ROOT/'analysis/tables'; LOG=ROOT/'analysis/logs'
def bh(p):
 p=np.asarray(p,float); n=len(p); o=np.argsort(p); q=np.empty(n)
 r=p[o]*n/np.arange(1,n+1); r=np.minimum.accumulate(r[::-1])[::-1]; q[o]=np.minimum(r,1); return q

counts=pd.read_csv(ROOT/'data/raw/GSE152075/counts_filtered.csv.gz',index_col=0)
counts=counts.loc[~counts.index.duplicated(keep='first')]
meta=pd.read_csv(ROOT/'data/raw/GSE152075/metadata.csv').set_index('sample')
assert set(counts.columns)==set(meta.index)
meta=meta.loc[counts.columns]
meta['pos']=(meta.positivity=='pos').astype(int)
meta['male']=meta.gender.map({'M':1,'F':0})
meta['age']=pd.to_numeric(meta.age,errors='coerce')
meta['ct']=pd.to_numeric(meta.ct_value,errors='coerce')

# DESeq-style median-ratio library size factors using genes positive in every library.
positive=(counts>0).all(axis=1)
gm=np.exp(np.log(counts.loc[positive]).mean(axis=1))
ratios=counts.loc[positive].div(gm,axis=0)
sf=ratios.median(axis=0)
assert (sf>0).all()
norm=counts.div(sf,axis=1)
log=np.log2(norm+1)
log.to_pickle(ROOT/'analysis/tables/GSE152075_log2_norm.pkl')

markers={
 'neutrophil':['FCGR3B','CSF3R','CXCR2','S100A8','S100A9','S100A12','MMP8','MMP9','LCN2','CEACAM8','DEFA4','ELANE','MPO','AZU1','PRTN3'],
 'monocyte':['CD14','VCAN','FCN1','CTSS','CD68','CSF1R','TYROBP','FCGR1A'],
 'tnk':['CD3D','CD3E','CD3G','CD8A','NKG7','GNLY','KLRD1','IL7R'],
 'bcell':['CD19','MS4A1','CD79A','CD79B'],
 'epithelial':['EPCAM','KRT8','KRT18','KRT19','KRT5','KRT14','TP63','MUC1','SCGB1A1','FOXJ1','MUC5AC','MUC5B'],
}
modules={
 'PARP_family':['PARP1','PARP2','PARP3','PARP4','PARP9','PARP10','PARP12','PARP14','PARP15','PARG'],
 'interferon_antiviral':['ISG15','IFIT1','IFIT2','IFIT3','IFI6','IFI27','OAS1','OAS2','OAS3','MX1','MX2','STAT1','IRF7','ISG20'],
 'inflammatory_NFkB_cytokine':['NFKB1','NFKB2','RELA','RELB','NFKBIA','NFKBIZ','TNF','IL1B','IL6','CXCL8','CCL2','CCL3','CCL4','CXCL10'],
 'apoptosis':['BAX','BAK1','BCL2','BCL2L1','BID','CASP3','CASP7','CASP8','CASP9','APAF1','CYCS','FAS','FADD','TNFRSF10B'],
 'necroptosis':['RIPK1','RIPK3','MLKL','ZBP1','PGAM5'],
 'pyroptosis':['NLRP3','PYCARD','CASP1','CASP4','CASP5','GSDMD','GSDME','IL18','IL1B'],
 'neutrophil_NETosis':['S100A8','S100A9','S100A12','MPO','ELANE','DEFA4','LCN2','MMP8','MMP9','PADI4','ITGAM','FCGR3B'],
 'T_cell':['CD3D','CD3E','CD3G','CD4','CD8A','CD8B','IL7R','CCR7'],
 'B_NK_cell':['CD19','MS4A1','CD79A','CD79B','NKG7','GNLY','KLRD1'],
}
z=log.sub(log.mean(axis=1),axis=0).div(log.std(axis=1).replace(0,np.nan),axis=0)
scores=pd.DataFrame({name:z.loc[[g for g in genes if g in z.index]].mean(axis=0) for name,genes in {**markers,**modules}.items()})
scores.to_csv(OUT/'GSE152075_module_and_composition_scores.csv')

def design(df, terms):
 X=pd.DataFrame({'intercept':np.ones(len(df))},index=df.index)
 for term in terms:
  if term=='batch':
   d=pd.get_dummies(df.batch,prefix='batch',drop_first=True,dtype=float)
   X=pd.concat([X,d],axis=1)
  else: X[term]=pd.to_numeric(df[term],errors='coerce').astype(float)
 return X

def fit_genes(df, terms, Y):
 X=design(df,terms)
 good=~X.isna().any(axis=1)
 X=X.loc[good]; df=df.loc[good]
 Xv=X.to_numpy(float); n,p=Xv.shape
 Yv=Y.loc[:,df.index].to_numpy(float)
 inv=np.linalg.pinv(Xv.T@Xv)
 B=Yv@Xv@inv
 resid=Yv-B@Xv.T
 sigma2=(resid**2).sum(axis=1)/(n-p)
 return {'X':X,'df':df,'genes':list(Y.index),'B':B,'se':np.sqrt(np.maximum(sigma2[:,None]*np.diag(inv)[None,:],1e-30)),'n':n,'p':p,'dfres':n-p,'inv':inv}

def contrast(fit,term):
 names=list(fit['X'].columns); k=names.index(term) if term in names else None
 if k is None: return None
 B=fit['B'][:,k]; se=fit['se'][:,k]; t=B/se; p=2*stats.t.sf(np.abs(t),fit['dfres'])
 out=pd.DataFrame({'gene':fit['genes'],'effect_log2norm':B,'se':se,'t':t,'p':p})
 out['fdr']=bh(out.p)
 crit=stats.t.ppf(.975,fit['dfres']); out['ci_low']=B-crit*se; out['ci_high']=B+crit*se
 return out.sort_values('p').reset_index(drop=True)

def robust(df,y,terms,term):
 X=design(df,terms); good=~X.isna().any(axis=1); X=X.loc[good].astype(float); d=df.loc[good]
 Xv=X.to_numpy(float); yv=y.loc[d.index].to_numpy(float)
 n,pdim=Xv.shape; inv=np.linalg.pinv(Xv.T@Xv); beta=inv@Xv.T@yv
 resid=yv-Xv@beta; leverage=np.einsum('ij,jk,ik->i',Xv,inv,Xv); u=resid/(1-leverage)
 cov=inv@(Xv.T@(Xv*(u*u)[:,None]))@inv
 k=list(X.columns).index(term); effect=beta[k]; se=np.sqrt(cov[k,k])
 r2=1-(resid**2).sum()/((yv-yv.mean())**2).sum()
 return {'n':n,'effect':float(effect),'se':float(se),'p':float(2*stats.norm.sf(abs(effect/se))),'ci_low':float(effect-1.96*se),'ci_high':float(effect+1.96*se),'r2':float(r2)}

results={}
settings=[('all_unadjusted',meta,['pos']),('all_batch_adjusted',meta,['pos','batch']),('overlap_batches_CRT',meta[meta.batch.isin(['C','R','T'])],['pos','batch']),('R_batch_only',meta[meta.batch=='R'],['pos'])]
for name,df,terms in settings:
 fit=fit_genes(df,terms,log)
 gr=contrast(fit,'pos'); gr.to_csv(OUT/f'GSE152075_{name}_all_genes.csv',index=False)
 mr=[]
 for module in modules:
  fm=fit_genes(df,terms,scores[[module]].T)
  rm=contrast(fm,'pos')
  row=rm.iloc[0].to_dict(); row['module']=module; mr.append(row)
 mr=pd.DataFrame(mr); mr['fdr_modules']=bh(mr.p); mr.to_csv(OUT/f'GSE152075_{name}_modules.csv',index=False)
 rp=robust(df,log.loc['PARP1'],terms,'pos')
 parp=gr[gr.gene=='PARP1'].iloc[0].to_dict()
 results[name]={'n':fit['n'],'n_pos':int(fit['df'].pos.sum()),'n_neg':int((1-fit['df'].pos).sum()),'PARP1_HC3':rp,'PARP1_OLS':parp,'modules':mr.to_dict('records')}

# Within positives: Ct (higher Ct means less viral RNA) with batch adjustment.
pos=meta[meta.pos==1].copy()
for name,terms in [('ct_spearman',[]),('ct_batch_adjusted',['ct','batch']),('ct_batch_age_sex',['ct','batch','age','male'])]:
 if name=='ct_spearman':
  rr=[]
  for feature in ['PARP1']+list(modules):
   y=log.loc['PARP1'] if feature=='PARP1' else scores[feature]
   d=pd.DataFrame({'ct':pos.ct,'y':y.loc[pos.index]}).dropna()
   rho,p=stats.spearmanr(d.ct,d.y); rr.append({'feature':feature,'n':len(d),'rho':rho,'p':p})
  rr=pd.DataFrame(rr); rr['fdr']=bh(rr.p); rr.to_csv(OUT/f'GSE152075_{name}.csv',index=False)
  results[name]=rr.to_dict('records')
 else:
  fit=fit_genes(pos,terms,log); gr=contrast(fit,'ct'); gr.to_csv(OUT/f'GSE152075_{name}_all_genes.csv',index=False)
  mr=[]
  for module in modules:
   fm=fit_genes(pos,terms,scores[[module]].T); rm=contrast(fm,'ct'); row=rm.iloc[0].to_dict(); row['module']=module; mr.append(row)
  mr=pd.DataFrame(mr); mr['fdr_modules']=bh(mr.p); mr.to_csv(OUT/f'GSE152075_{name}_modules.csv',index=False)
  results[name]={'n':fit['n'],'PARP1':gr[gr.gene=='PARP1'].iloc[0].to_dict(),'modules':mr.to_dict('records')}

# Composition sensitivity for the batch-overlap comparison.
comp_terms=['pos','batch','score_neutrophil','score_monocyte','score_tnk','score_bcell','score_epithelial']
# design() only handles simple numeric terms plus batch; scores are columns in meta, so attach them.
for c in [x for x in scores.columns if x.startswith(('neutrophil','monocyte','tnk','bcell','epithelial'))]: meta['score_'+c] if False else None
for c in ['neutrophil','monocyte','tnk','bcell','epithelial']: meta['score_'+c]=scores[c]
df=meta[meta.batch.isin(['C','R','T'])]
fit=fit_genes(df,comp_terms,log); gr=contrast(fit,'pos'); gr.to_csv(OUT/'GSE152075_overlap_composition_all_genes.csv',index=False)
results['overlap_composition']={'n':fit['n'],'PARP1':gr[gr.gene=='PARP1'].iloc[0].to_dict()}

results['provenance']={'counts_shape':list(counts.shape),'size_factor_summary':sf.describe().to_dict(),'positive_genes_for_size_factors':int(positive.sum()),
 'sha256':{f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ['data/raw/GSE152075/counts_filtered.csv.gz','data/raw/GSE152075/metadata.csv']},
 'batch_by_positivity':pd.crosstab(meta.batch,meta.pos).to_dict()}
def clean(o):
 if isinstance(o,dict): return {str(k):clean(v) for k,v in o.items()}
 if isinstance(o,list): return [clean(v) for v in o]
 if isinstance(o,(np.integer,)): return int(o)
 if isinstance(o,(np.floating,)): return None if not np.isfinite(o) else float(o)
 if isinstance(o,float) and not np.isfinite(o): return None
 return o
(LOG/'GSE152075_results.json').write_text(json.dumps(clean(results),indent=2))
for name in ['all_unadjusted','all_batch_adjusted','overlap_batches_CRT','R_batch_only']:
 x=results[name]; print('\n',name,'n',x['n'],'pos/neg',x['n_pos'],x['n_neg']); print('PARP1',x['PARP1_HC3'])
 print(pd.DataFrame(x['modules'])[['module','effect_log2norm','p','fdr_modules']].to_string(index=False))
print('\nCt Spearman'); print(pd.DataFrame(results['ct_spearman']).to_string(index=False))
print('\nCt adjusted PARP1',results['ct_batch_adjusted']['PARP1'])
