#!/usr/bin/env python3
import gzip, csv, json, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

ROOT=Path('/app')
DATA=ROOT/'analysis/data'
OUT=ROOT/'analysis/output'
OUT.mkdir(exist_ok=True)

def read_series(path):
    meta={}; titles={}; title_values=[]; gsms=[]; expr=None
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt',errors='replace') as f:
        for line in f:
            if line.startswith('!Sample_geo_accession'):
                gsms=next(csv.reader([line],delimiter='\t',quotechar='"'))[1:]
            elif line.startswith('!Sample_title'):
                title_values=next(csv.reader([line],delimiter='\t',quotechar='"'))[1:]
            elif line.startswith('!Sample_characteristics_ch1'):
                vals=next(csv.reader([line],delimiter='\t',quotechar='"'))[1:]
                for gsm,v in zip(gsms,vals):
                    if ':' in v:
                        k,x=v.split(':',1)
                        meta.setdefault(gsm,{})[k.strip().lower()]=x.strip()
            elif line.startswith('!series_matrix_table_begin'):
                expr=pd.read_csv(f,sep='\t',quotechar='"',index_col=0,low_memory=False)
                break
    expr.index=expr.index.astype(str)
    titles=dict(zip(gsms,title_values))
    return expr, pd.DataFrame.from_dict(meta,orient='index'), pd.Series(titles), gsms

def lt_id(x):
    m=re.match(r'(LT\d+)',str(x))
    return m.group(1) if m else None

def numeric(series):
    return pd.to_numeric(series.replace({'--':np.nan,'':np.nan,'NA':np.nan}),errors='coerce')

def fit_ols(y, X, label):
    ok=np.isfinite(y) & np.isfinite(X).all(axis=1)
    yy=y[ok]; XX=X[ok]
    model=sm.OLS(yy,XX).fit(cov_type='HC3')
    idx=list(X.columns).index(label)
    ci=model.conf_int().loc[label]
    return dict(n=int(ok.sum()),beta=float(model.params[label]),se=float(model.bse[label]),
                ci_low=float(ci[0]),ci_high=float(ci[1]),p=float(model.pvalues[label]),
                r2=float(model.rsquared))

def bh(p):
    p=np.asarray(p,float); n=len(p); order=np.argsort(p); q=np.empty(n)
    ranked=p[order]*n/np.arange(1,n+1)
    ranked=np.minimum.accumulate(ranked[::-1])[::-1]
    q[order]=np.minimum(ranked,1)
    return q

def genome_wide(expr, meta, gsms, diagnosis_col, ipf='IPF/UIP', control='control', covariates=None):
    ids=[g for g in gsms if g in expr.columns and meta.loc[g,diagnosis_col] in [ipf,control]]
    md=meta.loc[ids]
    age=numeric(md.get('age',pd.Series(index=ids,dtype=float))).copy()
    age[age<=0]=np.nan
    # For genome-wide screen use median age for the single invalid/missing control age.
    age=age.fillna(age.median())
    rin=numeric(md.get('rin',pd.Series(index=ids,dtype=float))).fillna(method='ffill') if 'rin' in md else pd.Series(np.nan,index=ids)
    sex=md.get('gender',md.get('sex',pd.Series('',index=ids))).fillna('missing').astype(str)
    smoke=md.get('smoking status',md.get('smoker?',pd.Series('',index=ids))).fillna('missing').astype(str)
    diagnosis=(md[diagnosis_col]==ipf).astype(float)
    cols={'Intercept':np.ones(len(ids)),'IPF':diagnosis.to_numpy(),'age':age.to_numpy(),
          'sex':pd.Categorical(sex).codes,'smoke':pd.Categorical(smoke).codes}
    # Use one-hot rather than numeric codes for categorical variables.
    X=pd.DataFrame({'Intercept':np.ones(len(ids)),'IPF':diagnosis.to_numpy(),'age':age.to_numpy()},index=ids)
    X=pd.concat([X,pd.get_dummies(sex,prefix='sex',drop_first=True,dtype=float),
                 pd.get_dummies(smoke,prefix='smoke',drop_first=True,dtype=float)],axis=1)
    if 'rin' in md:
        rr=rin.copy(); rr=rr.fillna(rr.median()); X['rin']=rr.to_numpy()
    X=X.astype(float)
    Y=expr[ids].T.to_numpy(float)
    good=np.isfinite(Y).all(axis=0)
    Y=Y[:,good]; genes=expr.index[good]
    XtX_inv=np.linalg.inv(X.to_numpy().T@X.to_numpy())
    B=XtX_inv@X.to_numpy().T@Y
    resid=Y-X.to_numpy()@B
    df_resid=len(ids)-X.shape[1]
    sigma2=(resid**2).sum(axis=0)/df_resid
    se=np.sqrt(XtX_inv[1,1]*sigma2)
    t=B[1]/se
    p=2*stats.t.sf(np.abs(t),df_resid)
    q=bh(p)
    return pd.DataFrame({'gene_row':genes,'beta_IPF':B[1],'t':t,'p':p,'q':q}).set_index('gene_row')

def summarize_gse32537():
    expr,meta,titles,gsms=read_series(DATA/'GSE32537_series_matrix.txt.gz')
    annot={}
    with gzip.open(DATA/'GPL6244.annot.gz','rt',errors='replace') as f:
        for line in f:
            if line.startswith('ID\t'): break
        for row in csv.reader(f,delimiter='\t'):
            if len(row)>2 and row[2]: annot[row[0]]=row[2]
    tnik_rows=[k for k,v in annot.items() if v=='TNIK' and k in expr.index]
    assert len(tnik_rows)==1, tnik_rows
    row=tnik_rows[0]
    y=expr.loc[row]
    md=meta.copy()
    md['age_num']=numeric(md['age']); md.loc[md.age_num<=0,'age_num']=np.nan
    md['rin_num']=numeric(md['rin'])
    md['smoke']=md['smoking status'].replace({'--':np.nan}).fillna('missing')
    ipf=md['final diagnosis']=='IPF/UIP'; ctl=md['final diagnosis']=='control'
    ids=list(md.index[ipf|ctl])
    X=pd.DataFrame(index=ids)
    X['Intercept']=1.0; X['IPF']=ipf.loc[ids].astype(float)
    X['age']=md.loc[ids,'age_num']; X['rin']=md.loc[ids,'rin_num']
    X=pd.concat([X,pd.get_dummies(md.loc[ids,'gender'],prefix='sex',drop_first=True,dtype=float),
                 pd.get_dummies(md.loc[ids,'smoke'],prefix='smoke',drop_first=True,dtype=float)],axis=1)
    diag=fit_ols(y.loc[ids].to_numpy(),X,'IPF')
    a=y[md.index[ipf]].to_numpy(); b=y[md.index[ctl]].to_numpy()
    unadj=dict(ipf_n=len(a),control_n=len(b),ipf_mean=float(a.mean()),control_mean=float(b.mean()),
               difference=float(a.mean()-b.mean()),welch_p=float(stats.ttest_ind(a,b,equal_var=False).pvalue),
               mannwhitney_p=float(stats.mannwhitneyu(a,b).pvalue))
    sev={}
    for key,label in [('fvc pre-bronchodilator % predicted','FVC'),('dlco % predicted','DLCO'),("st. george's total score",'SGRQ')]:
        use=md.index[ipf].copy()
        x=numeric(md.loc[use,key])
        ok=x.notna() & y.loc[use].notna()
        xx=x[ok].to_numpy(); yy=y.loc[use][ok].to_numpy()
        rho=stats.spearmanr(xx,yy)
        pear=stats.pearsonr(xx,yy)
        Xs=pd.DataFrame(index=use)
        Xs['Intercept']=1.0
        if label in ['FVC','DLCO']:
            Xs['severity_per10']=x/10.0
        else:
            Xs['severity_per10']=x/10.0
        Xs['age']=md.loc[use,'age_num']; Xs['rin']=md.loc[use,'rin_num']
        Xs=pd.concat([Xs,pd.get_dummies(md.loc[use,'gender'],prefix='sex',drop_first=True,dtype=float),
                      pd.get_dummies(md.loc[use,'smoke'],prefix='smoke',drop_first=True,dtype=float)],axis=1)
        # Missing severity rows are excluded inside fit_ols.
        sev[label]=dict(n=int(ok.sum()),spearman_rho=float(rho.statistic),spearman_p=float(rho.pvalue),
                        pearson_r=float(pear.statistic),pearson_p=float(pear.pvalue),
                        adjusted=fit_ols(y.loc[use].to_numpy(),Xs,'severity_per10'))
    gwas=genome_wide(expr,meta,gsms,'final diagnosis')
    tg=gwas.loc[row]
    rank_p=int(gwas.p.rank(method='min').loc[row])
    summary=dict(dataset='GSE32537',tnik_row=row,unadjusted=unadj,adjusted_IPF=diag,severity=sev,
                 transcriptome=dict(tested=int(len(gwas)),beta=float(tg.beta_IPF),p=float(tg.p),q=float(tg.q),rank_by_p=rank_p))
    samples=pd.DataFrame({'gsm':gsms,'title':titles.reindex(gsms).to_numpy(),
                          'diagnosis':md['final diagnosis'],'TNIK_log2':y.reindex(gsms).to_numpy(),
                          'FVC':numeric(md['fvc pre-bronchodilator % predicted']).reindex(gsms).to_numpy(),
                          'DLCO':numeric(md['dlco % predicted']).reindex(gsms).to_numpy()})
    samples.to_csv(OUT/'GSE32537_tnik_samples.csv',index=False)
    return summary,set(titles.map(lt_id).dropna())

def summarize_gse47460(old_lt):
    expr,meta,titles,gsms=read_series(DATA/'GSE47460-GPL14550_series_matrix.txt.gz')
    probes={}
    with open(DATA/'GPL14550.soft',errors='replace') as f:
        for line in f:
            if line.startswith('!platform_table_begin'): break
        header=None
        for row in csv.reader(f,delimiter='\t'):
            if header is None:
                header=row; si=header.index('GENE_SYMBOL'); continue
            if len(row)>si and row[si]=='TNIK': probes[row[0]]=row[si]
    present=[p for p in probes if p in expr.index]
    assert present, probes
    y=expr.loc[present].mean(axis=0)
    md=meta.copy()
    md['age_num']=numeric(md['age'])
    md['smoke']=md['smoker?'].fillna('missing')
    md['sex']=md['sex'].fillna('missing')
    is_ipf=md['ild subtype'].fillna('').str.contains('2-UIP/IPF',regex=False)
    is_ctl=md['disease state'].eq('Control')
    lt=titles.map(lt_id)
    md['lt']=lt
    out={}
    for subset,mask_extra in [('all',pd.Series(True,index=md.index)),
                              ('nonoverlap_GSE32537',~md['lt'].isin(old_lt))]:
        use=(is_ipf|is_ctl)&mask_extra
        ids=list(md.index[use])
        X=pd.DataFrame(index=ids)
        X['Intercept']=1.0; X['IPF']=is_ipf.loc[ids].astype(float); X['age']=md.loc[ids,'age_num']
        X=pd.concat([X,pd.get_dummies(md.loc[ids,'sex'],prefix='sex',drop_first=True,dtype=float),
                     pd.get_dummies(md.loc[ids,'smoke'],prefix='smoke',drop_first=True,dtype=float)],axis=1)
        adj=fit_ols(y.loc[ids].to_numpy(),X,'IPF')
        a=y[md.index[is_ipf&mask_extra]].to_numpy(); b=y[md.index[is_ctl&mask_extra]].to_numpy()
        unadj=dict(ipf_n=len(a),control_n=len(b),ipf_mean=float(a.mean()),control_mean=float(b.mean()),
                   difference=float(a.mean()-b.mean()),welch_p=float(stats.ttest_ind(a,b,equal_var=False).pvalue),
                   mannwhitney_p=float(stats.mannwhitneyu(a,b).pvalue))
        sev={}
        for key,label in [('%predicted fvc (pre-bd)','FVC'),('%predicted dlco','DLCO')]:
            use2=md.index[is_ipf&mask_extra]
            x=numeric(md.loc[use2,key]); ok=x.notna()&y.loc[use2].notna()
            xx=x[ok].to_numpy(); yy=y.loc[use2][ok].to_numpy()
            rho=stats.spearmanr(xx,yy); pear=stats.pearsonr(xx,yy)
            Xs=pd.DataFrame(index=use2)
            Xs['Intercept']=1.0; Xs['severity_per10']=x/10.0; Xs['age']=md.loc[use2,'age_num']
            Xs=pd.concat([Xs,pd.get_dummies(md.loc[use2,'sex'],prefix='sex',drop_first=True,dtype=float),
                          pd.get_dummies(md.loc[use2,'smoke'],prefix='smoke',drop_first=True,dtype=float)],axis=1)
            sev[label]=dict(n=int(ok.sum()),spearman_rho=float(rho.statistic),spearman_p=float(rho.pvalue),
                            pearson_r=float(pear.statistic),pearson_p=float(pear.pvalue),
                            adjusted=fit_ols(y.loc[use2].to_numpy(),Xs,'severity_per10'))
        out[subset]=dict(unadjusted=unadj,adjusted_IPF=adj,severity=sev)
    gwas=genome_wide(expr,meta,gsms,'ild subtype',ipf='2-UIP/IPF',control='__CONTROL__') if False else None
    samples=pd.DataFrame({'gsm':gsms,'title':titles.reindex(gsms).to_numpy(),'LT':lt.reindex(gsms).to_numpy(),
                          'IPF':is_ipf.reindex(gsms).to_numpy(),'control':is_ctl.reindex(gsms).to_numpy(),
                          'nonoverlap':(~md['lt'].isin(old_lt)).reindex(gsms).to_numpy(),
                          'TNIK_log2':y.reindex(gsms).to_numpy(),
                          'FVC':numeric(md['%predicted fvc (pre-bd)']).reindex(gsms).to_numpy(),
                          'DLCO':numeric(md['%predicted dlco']).reindex(gsms).to_numpy()})
    samples.to_csv(OUT/'GSE47460_tnik_samples.csv',index=False)
    return dict(dataset='GSE47460',tnik_probes=present,overlap_with_GSE32537=int(md['lt'].isin(old_lt).sum()),**out)

if __name__=='__main__':
    a,old=summarize_gse32537()
    b=summarize_gse47460(old)
    result={'GSE32537':a,'GSE47460':b}
    with open(OUT/'bulk_results.json','w') as f: json.dump(result,f,indent=2)
    print(json.dumps(result,indent=2))
