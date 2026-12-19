#!/usr/bin/env python3
from pathlib import Path
import numpy as np,pandas as pd,scipy.stats as st
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

ROOT=Path('/app');RES=ROOT/'analysis/results';CACHE=ROOT/'analysis/cache'

def fit_all(expr,meta,dataset,contrast,predictors):
    work=meta[predictors].copy()
    for c in predictors:
        if c!='region': work[c]=pd.to_numeric(work[c],errors='coerce')
    work=work.dropna();ids=work.index
    xdf=pd.get_dummies(work,drop_first=True,dtype=float)
    xdf=sm.add_constant(xdf,has_constant='add');x=xdf.to_numpy(float)
    y=expr.loc[:,ids].to_numpy(float)
    finite=np.isfinite(y).all(axis=1)
    y=y[finite];genes=expr.index[finite]
    inv=np.linalg.pinv(x.T@x);coef=inv@x.T@y.T
    resid=y.T-x@coef;df=max(x.shape[0]-x.shape[1],1)
    sigma2=(resid**2).sum(axis=0)/df
    term=predictors[0]
    j=list(xdf.columns).index(term)
    se=np.sqrt(np.maximum(sigma2*inv[j,j],1e-30))
    beta=coef[j];tv=beta/se;pv=2*st.t.sf(np.abs(tv),df)
    out=pd.DataFrame({'dataset':dataset,'contrast':contrast,'gene':genes,'n':len(ids),
                      'beta':beta,'se':se,'t':tv,'p':pv})
    out['q']=np.nan
    good=np.isfinite(pv)
    out.loc[good,'q']=multipletests(pv[good],method='fdr_bh')[1]
    return out

sigs=[]
# GSE131617 region-specific and donor-averaged, region-centered.
name='GSE131617';expr=pd.read_pickle(CACHE/f'{name}_gene_expression.pkl')
meta=pd.read_csv(RES/f'{name}_analysis_metadata.tsv',sep='\t',index_col=0)
pred=['stage_numeric','age','pmi','sexM']
for region in ['EC','FC','TC']:
    ids=meta.index[meta.region==region]
    sigs.append(fit_all(expr[ids],meta.loc[ids],name,region,pred))
region_means={}
for region in meta.region.unique():
    ids=meta.index[meta.region==region]
    region_means[region]=expr[ids].mean(axis=1)
centered=expr.copy()
for region in meta.region.unique():
    ids=meta.index[meta.region==region]
    centered[ids]=expr[ids].sub(region_means[region],axis=0)
donor_ids=sorted(meta['subject id'].unique())
donor_expr=pd.DataFrame({donor:centered.loc[:,meta.index[meta['subject id']==donor]].mean(axis=1) for donor in donor_ids})
donor_meta=meta.groupby('subject id').first().loc[donor_ids]
sigs.append(fit_all(donor_expr,donor_meta,name,'donor_average_region_centered',pred))
# Other bulk cohorts.
for name,pred,label in [
    ('GSE106241',['braak_actual','age','sexM','rin'],'Braak0_VI'),
    ('GSE1297',['braak_actual','age','sexM','pmi'],'Braak1_VI')]:
    expr=pd.read_pickle(CACHE/f'{name}_gene_expression.pkl')
    meta=pd.read_csv(RES/f'{name}_analysis_metadata.tsv',sep='\t',index_col=0)
    sigs.append(fit_all(expr,meta,name,label,pred))
ad=pd.concat(sigs,ignore_index=True)
ad.to_csv(RES/'ad_stage_transcriptome_signatures.tsv.gz',sep='\t',index=False,compression='gzip')
print('AD signature rows',ad.shape)
print(ad[ad.gene=='GLS'][['dataset','contrast','n','beta','t','p','q']].to_string(index=False))

# Drug and GLS perturbation signatures.
drug=pd.read_csv(RES/'crizotinib_signatures.tsv',sep='\t')
drug['signature']=drug.dataset+'|'+drug.contrast
gls=pd.read_csv(RES/'lincs_gls_shrna_signatures.tsv',sep='\t')
gls['gene']=gls.symbol
gls['signature']='GLS_KD|'+gls.cell.astype(str)+'|'+gls.time.astype(str)
gls=gls.rename(columns={'q':'q_gls'})

rng=np.random.default_rng(20261217)
def reversal(ad_t,other_t,top_n=200,n_perm=1000):
    ad_t=np.asarray(ad_t);other_t=np.asarray(other_t)
    order=np.argsort(ad_t)
    up=order[-top_n:];down=order[:top_n]
    obs=other_t[down].mean()-other_t[up].mean()
    null=np.empty(n_perm)
    for b in range(n_perm):
        perm=rng.permutation(len(ad_t))
        null[b]=other_t[perm[:top_n]].mean()-other_t[perm[top_n:2*top_n]].mean()
    z=(obs-null.mean())/null.std(ddof=1)
    p_pos=(1+(null>=obs).sum())/(n_perm+1)
    p_neg=(1+(null<=obs).sum())/(n_perm+1)
    return obs,z,p_pos,p_neg

rows=[]
for ad_sig,ad_q in ad.groupby(['dataset','contrast']):
    a=ad_q[['gene','t','beta']].dropna().drop_duplicates('gene').set_index('gene')
    for drug_sig,d in drug.groupby('signature'):
        b=d[['gene','t','beta']].dropna().drop_duplicates('gene').set_index('gene')
        common=a.index.intersection(b.index)
        if len(common)<3000: continue
        av=a.loc[common,'t'].to_numpy();bv=b.loc[common,'t'].to_numpy()
        rho,rho_p=st.spearmanr(av,bv)
        score,z,pp,pn=reversal(av,bv)
        rows.append({'ad_dataset':ad_sig[0],'ad_contrast':ad_sig[1],'other_signature':drug_sig,
                     'other_type':'crizotinib','n_common':len(common),'spearman':rho,'spearman_p':rho_p,
                     'reversal_score':score,'reversal_z':z,'p_reversal_positive':pp,'p_reversal_negative':pn})
    for gls_sig,g in gls.groupby('signature'):
        b=g[['gene','t','beta']].dropna().drop_duplicates('gene').set_index('gene')
        common=a.index.intersection(b.index)
        if len(common)<500: continue
        av=a.loc[common,'t'].to_numpy();bv=b.loc[common,'t'].to_numpy()
        rho,rho_p=st.spearmanr(av,bv)
        score,z,pp,pn=reversal(av,bv,top_n=100)
        rows.append({'ad_dataset':ad_sig[0],'ad_contrast':ad_sig[1],'other_signature':gls_sig,
                     'other_type':'GLS_shRNA','n_common':len(common),'spearman':rho,'spearman_p':rho_p,
                     'reversal_score':score,'reversal_z':z,'p_reversal_positive':pp,'p_reversal_negative':pn})

# Direct crizotinib versus GLS-knockdown concordance on landmark genes.
for drug_sig,d in drug.groupby('signature'):
    b=d[['gene','t','beta']].dropna().drop_duplicates('gene').set_index('gene')
    for gls_sig,g in gls.groupby('signature'):
        h=g[['gene','t','beta']].dropna().drop_duplicates('gene').set_index('gene')
        common=b.index.intersection(h.index)
        if len(common)<500: continue
        dv=b.loc[common,'t'].to_numpy();gv=h.loc[common,'t'].to_numpy()
        rho,p=st.spearmanr(dv,gv)
        # Positive score means drug changes GLS-KD up/down genes in the same direction.
        order=np.argsort(gv);up=order[-100:];down=order[:100]
        obs=dv[up].mean()-dv[down].mean()
        null=[]
        for _ in range(500):
            perm=rng.permutation(len(dv))
            null.append(dv[perm[-100:]].mean()-dv[perm[:100]].mean())
        null=np.array(null)
        rows.append({'ad_dataset':'none','ad_contrast':'drug_vs_GLS_KD','other_signature':drug_sig+' || '+gls_sig,
                     'other_type':'crizotinib_vs_GLS_KD','n_common':len(common),'spearman':rho,'spearman_p':p,
                     'reversal_score':obs,'reversal_z':(obs-null.mean())/null.std(ddof=1),
                     'p_reversal_positive':(1+(null>=obs).sum())/501,
                     'p_reversal_negative':(1+(null<=obs).sum())/501})
conn=pd.DataFrame(rows)
conn.to_csv(RES/'signature_connectivity.tsv',sep='\t',index=False)
print('\nCRIZOTINIB-AD CONNECTIVITY (donor AD signature and all drug contrasts)\n')
q=conn[(conn.other_type=='crizotinib')&(conn.ad_contrast=='donor_average_region_centered')]
print(q[['ad_dataset','other_signature','n_common','spearman','reversal_score','reversal_z','p_reversal_positive','p_reversal_negative']].to_string(index=False))
print('\nGLS-KD vs AD\n')
q=conn[(conn.other_type=='GLS_shRNA')&(conn.ad_contrast=='donor_average_region_centered')]
print(q[['other_signature','n_common','spearman','reversal_score','reversal_z','p_reversal_positive','p_reversal_negative']].to_string(index=False))
print('\nCRIZOTINIB vs GLS-KD\n')
q=conn[conn.other_type=='crizotinib_vs_GLS_KD']
print(q[['other_signature','n_common','spearman','reversal_score','reversal_z','p_reversal_positive','p_reversal_negative']].to_string(index=False))
# Cross-cohort AD signature correlation.
wide=ad.pivot_table(index='gene',columns=['dataset','contrast'],values='t',aggfunc='first')
cc=wide.corr(method='spearman',min_periods=3000)
cc.to_csv(RES/'ad_stage_signature_spearman.tsv',sep='\t')
print('\nAD SIGNATURE SPEARMAN\n',cc.round(3).to_string())
