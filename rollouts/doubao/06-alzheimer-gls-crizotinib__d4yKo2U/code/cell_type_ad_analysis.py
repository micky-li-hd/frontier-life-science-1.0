#!/usr/bin/env python3
import gzip
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.stats as st
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

ROOT=Path('/app'); RES=ROOT/'analysis/results'; RAW=ROOT/'analysis/data/geo/GSE125050_raw'
meta=pd.read_csv(RES/'GSE125050_full_metadata.tsv',sep='\t').set_index('gsm')
files=sorted(RAW.glob('*.tsv.gz'))
series={}; counts={}
for path in files:
    gsm=path.name.split('_')[0]
    if gsm not in meta.index:
        continue
    d=pd.read_csv(path,sep='\t',comment='#')
    d=d.dropna(subset=['ID_REF'])
    d['ID_REF']=d.ID_REF.astype(str).str.replace(r'\.0$','',regex=True)
    series[gsm]=d.set_index('ID_REF')['VALUE']
    counts[gsm]=d.set_index('ID_REF')['count']
rpkm=pd.DataFrame(series); cnt=pd.DataFrame(counts)
rpkm=rpkm[~rpkm.index.duplicated(keep='first')]
cnt=cnt[~cnt.index.duplicated(keep='first')]
info={}
with gzip.open(ROOT/'analysis/data/Homo_sapiens.gene_info.gz','rt') as f:
    import csv
    for row in csv.DictReader(f,delimiter='\t'):
        info[row['GeneID']]=row['Symbol']
rpkm['symbol']=rpkm.index.map(info)
cnt['symbol']=cnt.index.map(info)
rpkm=rpkm.dropna(subset=['symbol']);cnt=cnt.dropna(subset=['symbol'])
rpkm=rpkm.groupby('symbol').max();cnt=cnt.groupby('symbol').sum()
logexpr=np.log2(rpkm+1)
logexpr.to_pickle(ROOT/'analysis/cache/GSE125050_gene_log2rpkm.pkl')
print('matrix',logexpr.shape)
print('GLS nonzero samples by cell type')
print(pd.DataFrame({'GLS':logexpr.loc['GLS'],'cell':meta['cell type'],'stage':meta['braak.score']}).groupby('cell').GLS.describe().to_string())
print('\nStage x cell')
print(pd.crosstab(meta['cell type'],meta['braak.score']).to_string())
print('\nDiagnosis x cell')
print(pd.crosstab(meta['cell type'],meta.diagnosis).to_string())

roman={'0':0,'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6}
meta['stage']=meta['braak.score'].map(roman)
meta['age_num']=pd.to_numeric(meta.expired_age.replace('>90','90'),errors='coerce')
meta['pmi_num']=pd.to_numeric(meta.pmi,errors='coerce')
meta['sexM']=(meta.Sex=='Male').astype(float)
meta.loc[meta.Sex=='NA','sexM']=np.nan
meta['sexUnknown']=(meta.Sex=='NA').astype(int)

markers={
 'astro_reactivity':['GFAP','AQP4','VIM','CD44','C3','SERPINA3','HSPB1','CHI3L1'],
 'astro_homeostatic':['ALDH1L1','SLC1A2','SLC1A3','GLUL'],
 'glutamatergic':['GRIN1','GRIN2B','GRIA1','GRIA2','CAMK2A','DLG4','HOMER1','SLC17A7'],
 'neuronal':['RBFOX3','SNAP25','SYN1','CAMK2A'],
 'microglial':['C1QA','C1QB','C1QC','TYROBP','AIF1'],
}
rows=[]; assoc=[]; means=[]
for cell in meta['cell type'].dropna().unique():
    ids=meta.index[meta['cell type']==cell]
    dat=meta.loc[ids].copy()
    dat['GLS']=logexpr.loc['GLS',ids]
    for predictors,label in [(['stage','age_num','sexM','pmi_num'],'age_sex_pmi'),
                             (['stage','age_num','sexM','sexUnknown','pmi_num'],'age_sexunknown_pmi')]:
        work=dat[['GLS']+predictors].dropna()
        if len(work)<len(predictors)+5: continue
        x=sm.add_constant(work[predictors])
        fit=sm.OLS(work.GLS,x).fit(cov_type='HC3',use_t=True)
        ci=fit.conf_int().loc['stage']
        rows.append({'cell':cell,'model':label,'n':len(work),'beta_per_Braak':fit.params.stage,
                     'se':fit.bse.stage,'p':fit.pvalues.stage,'ci_low':ci[0],'ci_high':ci[1],'r2':fit.rsquared})
    # Diagnosis contrast with same covariates.
    dat['AD']=(dat.diagnosis=='AD').astype(int)
    work=dat[['GLS','AD','age_num','sexM','sexUnknown','pmi_num']].dropna()
    if len(work)>10:
        x=sm.add_constant(work[['AD','age_num','sexM','sexUnknown','pmi_num']])
        fit=sm.OLS(work.GLS,x).fit(cov_type='HC3',use_t=True)
        ci=fit.conf_int().loc['AD']
        rows.append({'cell':cell,'model':'AD_vs_control','n':len(work),'beta_per_Braak':fit.params.AD,
                     'se':fit.bse.AD,'p':fit.pvalues.AD,'ci_low':ci[0],'ci_high':ci[1],'r2':fit.rsquared})
    for stage,g in dat.groupby('braak.score'):
        means.append({'cell':cell,'stage':stage,'n':len(g),'GLS_mean':g.GLS.mean(),'GLS_sd':g.GLS.std()})
    for score,genes in markers.items():
        present=[g for g in genes if g in logexpr.index]
        cell_expression=logexpr.loc[present,ids]
        z=cell_expression.apply(lambda r:(r-r.mean())/r.std(ddof=0),axis=1)
        dat[score]=z.mean(axis=0)
    for adjustment in ['covariates','stage_adjusted']:
        controls=['age_num','sexM','pmi_num']+(['stage'] if adjustment=='stage_adjusted' else [])
        for target in ['astro_reactivity','GFAP','AQP4','VIM','CD44','C3','SERPINA3','HSPB1','CHI3L1',
                       'SLC1A2','SLC1A3','GLUL','glutamatergic','neuronal','microglial']:
            if target not in dat: continue
            work=dat[['GLS',target]+controls].dropna()
            if len(work)<len(controls)+6: continue
            x=sm.add_constant(work[controls])
            gr=sm.OLS(work.GLS,x).fit().resid
            tr=sm.OLS(work[target],x).fit().resid
            rho,p=st.spearmanr(gr,tr)
            assoc.append({'cell':cell,'adjustment':adjustment,'target':target,'n':len(work),'rho':rho,'p':p})
res=pd.DataFrame(rows);assoc=pd.DataFrame(assoc)
assoc['q_within_cell_adjustment']=np.nan
for _,idx in assoc.groupby(['cell','adjustment']).groups.items():
    idx=list(idx);assoc.loc[idx,'q_within_cell_adjustment']=multipletests(assoc.loc[idx,'p'],method='fdr_bh')[1]
res.to_csv(RES/'GSE125050_gls_models.tsv',sep='\t',index=False)
assoc.to_csv(RES/'GSE125050_gls_associations.tsv',sep='\t',index=False)
pd.DataFrame(means).to_csv(RES/'GSE125050_gls_stage_means.tsv',sep='\t',index=False)
meta.to_csv(RES/'GSE125050_analysis_metadata.tsv',sep='\t')
print('\nMODELS\n',res.to_string(index=False))
print('\nASTRO AND GLUTAMATE ASSOCIATIONS\n',assoc[assoc.target.isin(['astro_reactivity','GFAP','AQP4','VIM','CD44','SLC1A2','GLUL','glutamatergic','neuronal'])].to_string(index=False))
