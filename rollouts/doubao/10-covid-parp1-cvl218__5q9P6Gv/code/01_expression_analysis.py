from pathlib import Path
import json, re, hashlib
import numpy as np
import pandas as pd
from scipy import stats

ROOT=Path('/app')
OUT=ROOT/'analysis'/'tables'; OUT.mkdir(parents=True,exist_ok=True)
LOG=ROOT/'analysis'/'logs'; LOG.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(20261217)

def bh(p):
    p=np.asarray(p,float); n=len(p); order=np.argsort(p); q=np.empty(n)
    ranked=p[order]*n/np.arange(1,n+1)
    ranked=np.minimum.accumulate(ranked[::-1])[::-1]
    q[order]=np.minimum(ranked,1)
    return q

def num(s): return pd.to_numeric(s.replace({':':np.nan,'unknown':np.nan,'NA':np.nan}),errors='coerce')

meta=pd.read_csv(ROOT/'data/raw/GSE157103/GSE157103_metadata.csv',index_col=0)
def sample_id(title):
    m=re.match(r'^(COVID|NONCOVID)_(\d+)_',title)
    return ('C' if m.group(1)=='COVID' else 'NC')+str(int(m.group(2)))
meta['sample_id']=meta['title'].map(sample_id)
meta['covid']=(meta['disease state:ch1']=='COVID-19').astype(int)
meta['icu']=(meta['icu:ch1']=='yes').astype(int)
meta['male']=meta['Sex:ch1'].map({'male':1,'female':0})
meta['age']=num(meta['age (years):ch1'])
meta['sofa']=num(meta['sofa:ch1'])
meta['crp']=num(meta['crp (mg/l):ch1'])
meta['ferritin']=num(meta['ferritin (ng/ml):ch1'])
meta['ddimer']=num(meta['ddimer (mg/l_feu):ch1'])
meta['ventilated']=(meta['mechanical ventilation:ch1']=='yes').astype(int)
meta=meta.set_index('sample_id',drop=False)
tpm=pd.read_csv(ROOT/'data/raw/GSE157103/GSE157103_genes.tpm.tsv',sep='\t',index_col=0)
tpm=tpm.loc[~tpm.index.duplicated(keep='first')]
common=[s for s in tpm.columns if s in meta.index]
assert len(common)==126 and set(common)==set(tpm.columns)
meta=meta.loc[common]
log=np.log2(tpm[common]+1)

# Verify that the separately mirrored RSEM expected-count matrix has the same sample order.
ec=pd.read_csv(ROOT/'data/raw/GSE157103/GSE157103_raw_counts.csv',index_col=0)
ec=ec.loc[~ec.index.duplicated(keep='first')]
ec_common=[g for g in ec.index if g in log.index]
sample_cor=[]
for i,s in enumerate(common):
    a=np.log1p(ec.loc[ec_common,ec.columns[i]].astype(float))
    b=log.loc[ec_common,s]
    sample_cor.append(stats.spearmanr(a,b).statistic)
parp_ec=ec.loc['PARP1',ec.columns[:len(common)]].astype(float).to_numpy()
parp_tpm=tpm.loc['PARP1',common].to_numpy(float)
parp_alignment_r=stats.pearsonr(np.log1p(parp_ec),np.log1p(parp_tpm)).statistic
qc=pd.DataFrame({'sample_id':common,'ec_tpm_spearman_across_genes':sample_cor})
qc.to_csv(OUT/'GSE157103_matrix_alignment_qc.csv',index=False)

# Marker-based blood composition axes, used only in sensitivity models.
markers={
 'neutrophil':['FCGR3B','CSF3R','CXCR2','S100A8','S100A9','S100A12','MMP8','MMP9','LCN2','CEACAM8','DEFA4','ELANE','MPO','AZU1','PRTN3'],
 'monocyte':['CD14','VCAN','FCN1','CTSS','CD68','CSF1R','TYROBP','FCGR1A'],
 'tnk':['CD3D','CD3E','CD3G','CD8A','NKG7','GNLY','KLRD1','IL7R'],
 'bcell':['CD19','MS4A1','CD79A','CD79B'],
}
z=(log.sub(log.mean(axis=1),axis=0)).div(log.std(axis=1).replace(0,np.nan),axis=0)
for name,genes in markers.items():
    use=[g for g in genes if g in z.index]
    meta['score_'+name]=z.loc[use].mean(axis=0)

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
module_scores=pd.DataFrame({name:z.loc[[g for g in genes if g in z.index]].mean(axis=0) for name,genes in modules.items()})
module_scores.to_csv(OUT/'GSE157103_module_scores.csv')

# Vectorized ordinary least squares for every gene. Effects are log2(TPM+1) units.
def ols_all(df, ymat, covariates):
    d=df.copy()
    cols=[]
    for c in covariates:
        if c not in d: raise KeyError(c)
        cols.append(c)
    d=d.dropna(subset=cols)
    X=np.column_stack([np.ones(len(d))]+[d[c].to_numpy(float) for c in covariates])
    Y=ymat.loc[:,d.index].to_numpy(float)  # genes x samples
    XtX_inv=np.linalg.pinv(X.T@X)
    B=Y@X@XtX_inv
    resid=Y-B@X.T
    n,p=X.shape; dfres=n-p
    sigma2=(resid**2).sum(axis=1)/dfres
    se=np.sqrt(np.maximum(sigma2[:,None]*np.diag(XtX_inv)[None,:],1e-30))
    tvals=B/se
    pvals=2*stats.t.sf(np.abs(tvals),dfres)
    return {'samples':d,'genes':list(ymat.index),'X':X,'B':B,'se':se,'t':tvals,'p':pvals,'df':dfres,'n':n,'pdim':p}

def gene_result(fit, term_index, genes=None):
    # term_index excludes intercept in the covariate list; matrix index +1.
    k=term_index+1
    all_genes=fit['genes']
    if genes is None: genes=all_genes
    else: genes=[g for g in genes if g in all_genes]
    idx=[all_genes.index(g) for g in genes]
    out=pd.DataFrame({'gene':genes,'effect_log2TPM':fit['B'][idx,k],'se':fit['se'][idx,k],'t':fit['t'][idx,k],'p':fit['p'][idx,k]})
    out['fdr']=bh(out.p)
    lo=out.effect_log2TPM-stats.t.ppf(.975,fit['df'])*out.se
    hi=out.effect_log2TPM+stats.t.ppf(.975,fit['df'])*out.se
    out['ci_low']=lo; out['ci_high']=hi
    return out.sort_values('p').reset_index(drop=True)

def robust_single(df, y, covariates, term):
    d=df.dropna(subset=covariates+[term]).copy()
    X=pd.DataFrame({'intercept':np.ones(len(d))},index=d.index)
    for c in covariates: X[c]=d[c].astype(float)
    Xv=X.to_numpy(float); yv=y.loc[d.index].to_numpy(float)
    n,pdim=Xv.shape; inv=np.linalg.pinv(Xv.T@Xv); beta=inv@Xv.T@yv
    resid=yv-Xv@beta; leverage=np.einsum('ij,jk,ik->i',Xv,inv,Xv)
    u=resid/(1-leverage)
    cov=inv@(Xv.T@(Xv*(u*u)[:,None]))@inv
    k=list(X.columns).index(term); effect=beta[k]; se=np.sqrt(cov[k,k])
    r2=1-(resid**2).sum()/((yv-yv.mean())**2).sum()
    return {'n':n,'effect':float(effect),'se':float(se),'p':float(2*stats.norm.sf(abs(effect/se))),
            'ci_low':float(effect-1.96*se),'ci_high':float(effect+1.96*se),
            'r2':float(r2),'df_resid':n-pdim}

results={}
# COVID effect in all hospitalized patients; ICU effect within COVID-19 only.
settings=[
 ('covid_age_sex',meta,['covid','age','male'],'covid',log),
 ('covid_age_sex_composition',meta,['covid','age','male','score_neutrophil','score_monocyte','score_tnk','score_bcell'],'covid',log),
 ('icu_within_covid_age_sex',meta[meta.covid==1],['icu','age','male'],'icu',log),
 ('icu_within_covid_composition',meta[meta.covid==1],['icu','age','male','score_neutrophil','score_monocyte','score_tnk','score_bcell'],'icu',log),
 ('ventilated_within_covid_age_sex',meta[meta.covid==1],['ventilated','age','male'],'ventilated',log),
]
all_gene_summaries={}
for name,df,covars,term,Y in settings:
    fit=ols_all(df,Y,covars)
    k=covars.index(term)
    gr=gene_result(fit,k)
    gr.to_csv(OUT/f'{name}_all_genes.csv',index=False)
    # Selected module scores, same design.
    mr=[]
    for module in module_scores.columns:
        tmp=module_scores[[module]].T
        # ols_all expects samples x genes; transpose logic: pass DataFrame genes as columns indexed samples.
        Ym=module_scores[[module]].T
        fitm=ols_all(df,Ym,covars)
        rm=gene_result(fitm,k,genes=[module])
        row=rm.iloc[0].to_dict(); row['module']=module; mr.append(row)
    mr=pd.DataFrame(mr); mr['fdr_modules']=bh(mr.p)
    mr.to_csv(OUT/f'{name}_modules.csv',index=False)
    # Prespecified PARP1 robust HC3 result and rank among all genes by p.
    rp=robust_single(df,log.loc['PARP1'],covars,term)
    parp_row=gr[gr.gene=='PARP1'].iloc[0]
    rank=int((gr.p < float(parp_row.p)).sum()+1)
    results[name]={'n':fit['n'],'n_covid':int(fit['samples'].covid.sum()) if 'covid' in fit['samples'] else None,
                   'n_icu':int(fit['samples'].icu.sum()) if 'icu' in fit['samples'] else None,
                   'n_nonicu':int((1-fit['samples'].icu).sum()) if 'icu' in fit['samples'] else None,
                   'PARP1_OLS':parp_row.to_dict(),'PARP1_HC3':rp,'PARP1_p_rank':rank,
                   'modules':mr.to_dict(orient='records')}
    all_gene_summaries[name]=gr

# Direct COVID-vs-nonCOVID contrasts within ICU strata, plus COVID x ICU interaction.
meta['covid_icu']=meta.covid*meta.icu
fit=ols_all(meta,log,['covid','icu','covid_icu','age','male'])
for term in ['covid','icu','covid_icu']:
    k=['covid','icu','covid_icu','age','male'].index(term)
    gene_result(fit,k).to_csv(OUT/f'interaction_{term}_all_genes.csv',index=False)
results['interaction']={'n':fit['n'],'PARP1':gene_result(fit,2,genes=['PARP1']).iloc[0].to_dict()}

# Non-COVID ICU control and COVID-only continuous severity correlations.
for subset_name,df in [('covid',meta[meta.covid==1]),('noncovid',meta[meta.covid==0]),('all',meta)]:
    corr=[]
    for var in ['sofa','crp','ferritin','ddimer']:
        for feature in ['PARP1']+list(module_scores.columns):
            y=log.loc['PARP1'] if feature=='PARP1' else module_scores[feature]
            d=df[[var]].copy(); d['feature_value']=y.loc[df.index]
            d=d.dropna()
            if len(d)>=10 and d[var].nunique()>2:
                rho,p=stats.spearmanr(d[var],d.feature_value)
                corr.append({'subset':subset_name,'variable':var,'feature':feature,'n':len(d),'rho':rho,'p':p})
    corr=pd.DataFrame(corr)
    if len(corr): corr['fdr_within_subset_var']=corr.groupby('variable').p.transform(bh)
    corr.to_csv(OUT/f'correlations_{subset_name}.csv',index=False)

# PARP1 correlations with individual inflammatory/innate genes within COVID and nonCOVID.
immune_genes=sorted(set(sum([modules[k] for k in ['interferon_antiviral','inflammatory_NFkB_cytokine','apoptosis','necroptosis','pyroptosis']],[])))
parp_cor=[]
for subset_name,df in [('covid',meta[meta.covid==1]),('noncovid',meta[meta.covid==0])]:
    for g in immune_genes:
        if g not in log.index: continue
        d=pd.DataFrame({'p':log.loc['PARP1',df.index],'g':log.loc[g,df.index]}).dropna()
        rho,p=stats.spearmanr(d.p,d.g)
        parp_cor.append({'subset':subset_name,'gene':g,'n':len(d),'rho':rho,'p':p})
parp_cor=pd.DataFrame(parp_cor); parp_cor['fdr']=parp_cor.groupby('subset').p.transform(bh)
parp_cor.to_csv(OUT/'PARP1_immune_gene_correlations.csv',index=False)

# Descriptive group values.
desc=[]
for label,df in [('all',meta),('covid',meta[meta.covid==1]),('noncovid',meta[meta.covid==0])]:
    for icu in [0,1]:
        sub=df[df.icu==icu]
        if len(sub)==0: continue
        for feature in ['PARP1']+list(module_scores.columns):
            vals=log.loc['PARP1',sub.index] if feature=='PARP1' else module_scores.loc[sub.index,feature]
            desc.append({'subset':label,'icu':icu,'n':len(sub),'feature':feature,'mean':vals.mean(),'sd':vals.std(),'median':vals.median()})
pd.DataFrame(desc).to_csv(OUT/'group_descriptives.csv',index=False)

# Source hashes and session provenance.
hashes={}
for f in ['data/raw/GSE157103/GSE157103_genes.tpm.tsv','data/raw/GSE157103/GSE157103_raw_counts.csv','data/raw/GSE157103/GSE157103_metadata.csv']:
    hashes[f]=hashlib.sha256((ROOT/f).read_bytes()).hexdigest()
results['provenance']={'sha256':hashes,'tpm_shape':list(tpm.shape),'ec_shape':list(ec.shape),
 'matrix_alignment_median_spearman':float(np.median(sample_cor)),
 'PARP1_EC_TPM_log_pearson':float(parp_alignment_r),
 'group_counts':meta.groupby(['covid','icu']).size().to_dict(),
 'missing_age':int(meta.age.isna().sum()),'missing_male':int(meta.male.isna().sum())}

def clean(o):
    if isinstance(o,dict): return {str(k):clean(v) for k,v in o.items()}
    if isinstance(o,list): return [clean(v) for v in o]
    if isinstance(o,(np.integer,)): return int(o)
    if isinstance(o,(np.floating,)): return None if not np.isfinite(o) else float(o)
    if isinstance(o,float) and not np.isfinite(o): return None
    return o
(LOG/'expression_results.json').write_text(json.dumps(clean(results),indent=2))
print(json.dumps(clean({'provenance':results['provenance'],'covid':{k:results['covid_age_sex'][k] for k in ['n','PARP1_OLS','PARP1_HC3','PARP1_p_rank']},'icu':{k:results['icu_within_covid_age_sex'][k] for k in ['n','n_icu','n_nonicu','PARP1_OLS','PARP1_HC3','PARP1_p_rank']}}),indent=2))
print('\nCOVID module effects')
print(pd.DataFrame(results['covid_age_sex']['modules'])[['module','effect_log2TPM','p','fdr_modules']].to_string(index=False))
print('\nICU module effects within COVID')
print(pd.DataFrame(results['icu_within_covid_age_sex']['modules'])[['module','effect_log2TPM','p','fdr_modules']].to_string(index=False))
