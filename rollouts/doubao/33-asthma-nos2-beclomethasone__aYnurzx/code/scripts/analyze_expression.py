#!/usr/bin/env python3
import csv, json, zipfile, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

ROOT=Path('/app')
RAW=ROOT/'data/raw/geo'
OUT=ROOT/'analysis/tables'
OUT.mkdir(parents=True,exist_ok=True)
GENES={'NOS1':'4842','NOS2':'4843','NOS3':'4846','POSTN':'10631','SERPINB2':'5055','CLCA1':'117949','CCL26':'10344','MUC5AC':'4586','FOXJ1':'2302'}

def read_sdrf(acc):
    with open(RAW/f'{acc}.sdrf.txt',newline='') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    return rows

def bh_frame(df,pcol='p'):
    df=df.copy(); df['q']=multipletests(df[pcol].fillna(1),method='fdr_bh')[1]; return df

def welch(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    r=stats.ttest_ind(x,y,equal_var=False,nan_policy='omit')
    nx,ny=len(x),len(y); sp=np.sqrt(((nx-1)*np.var(x,ddof=1)+(ny-1)*np.var(y,ddof=1))/(nx+ny-2))
    d=(np.mean(x)-np.mean(y))/sp if sp>0 else np.nan
    J=1-3/(4*(nx+ny)-9)
    return dict(n1=nx,n0=ny,mean1=np.mean(x),mean0=np.mean(y),diff=np.mean(x)-np.mean(y),log2FC=np.mean(x)-np.mean(y),hedges_g=d*J,t=r.statistic,p=r.pvalue,mannwhitney_p=stats.mannwhitneyu(x,y,alternative='two-sided').pvalue)

def load_67472():
    acc='E-GEOD-67472'; rows=read_sdrf(acc)
    sample_meta={}
    for row in rows:
        derived=row['Derived Array Data File']
        gsm=derived.split('_')[0]
        sample_meta[derived]={'gsm':gsm,'disease':row['Characteristics [disease state]'],'th2':row['Characteristics [th2 group]'],'sex':row['Characteristics [sex]'],'age':pd.to_numeric(row['Characteristics [age]'],errors='coerce')}
    z=zipfile.ZipFile(RAW/f'{acc}.processed.1.zip')
    series={}
    for name in z.namelist():
        with z.open(name) as f:
            d=pd.read_csv(f,sep='\t')
        series[name]=d.set_index('ID_REF')['VALUE']
    expr=pd.DataFrame(series)
    meta=pd.DataFrame([sample_meta[c] for c in expr.columns],index=expr.columns)
    expr.index=expr.index.astype(str).str.replace('_at','',regex=False)
    return expr,meta,acc

def map_agilent():
    rows=[]; header=None
    with open(RAW/'A-AGIL-28.adf.txt',errors='replace') as f:
        for line in f:
            if line.startswith('Block Column\t'):
                header=line.rstrip('\n').split('\t'); break
        assert header
        idx={name:i for i,name in enumerate(header)}
        for line in f:
            fields=line.rstrip('\n').split('\t')
            if len(fields)<=idx['Reporter Name']: continue
            reporter=fields[idx['Reporter Name']]
            locus=fields[idx['Composite Element Database Entry[locus]']] if idx['Composite Element Database Entry[locus]']<len(fields) else ''
            refseq=fields[idx['Composite Element Database Entry[refseq]']] if idx['Composite Element Database Entry[refseq]']<len(fields) else ''
            ensembl=fields[idx['Composite Element Database Entry[ensembl]']] if idx['Composite Element Database Entry[ensembl]']<len(fields) else ''
            comment=fields[idx['Composite Element Comment']] if idx['Composite Element Comment']<len(fields) else ''
            rows.append((reporter,locus,refseq,ensembl,comment))
    ann=pd.DataFrame(rows,columns=['probe','symbol','refseq','ensembl','description'])
    ann=ann.drop_duplicates('probe')
    return ann

def load_63142():
    acc='E-GEOD-63142'; rows=read_sdrf(acc)
    sample_meta={}
    for row in rows:
        derived=row['Derived Array Data File']
        gsm=derived.split('_')[0]
        sample_meta[derived]={'gsm':gsm,'disease':row['Characteristics [disease]'],'source_name':row['Comment [Sample_source_name]'],'sample_description':row['Comment [Sample_description]']}
    z=zipfile.ZipFile(RAW/f'{acc}.processed.1.zip')
    series={}
    for name in z.namelist():
        with z.open(name) as f: d=pd.read_csv(f,sep='\t')
        series[name]=d.set_index('Reporter Identifier')['VALUE']
    expr=pd.DataFrame(series)
    meta=pd.DataFrame([sample_meta[c] for c in expr.columns],index=expr.columns)
    ann=map_agilent(); ann.to_csv(OUT/'agilent_annotation.csv',index=False)
    return expr,meta,acc,ann

def cohort_67472(expr,meta):
    lines=[]; stats_rows=[]
    control_label='healthy' if (meta.disease=='healthy').any() else 'normal'
    groups={'normal':meta.index[meta.disease==control_label],'asthma':meta.index[meta.disease=='asthma']}
    print('67472 group counts',meta.groupby(['disease','th2'],dropna=False).size().to_dict())
    for gene,entrez in GENES.items():
        if entrez not in expr.index:
            print('MISSING',gene,entrez); continue
        v=expr.loc[entrez]
        rec={'gene':gene,'entrez':entrez,'cohort':'GSE67472'}
        for comparison,a,b in [('asthma_vs_normal',groups['asthma'],groups['normal']),('th2high_vs_normal',meta.index[(meta.disease=='asthma')&(meta.th2=='high')],groups['normal']),('th2low_vs_normal',meta.index[(meta.disease=='asthma')&(meta.th2=='low')],groups['normal']),('th2high_vs_th2low',meta.index[(meta.disease=='asthma')&(meta.th2=='high')],meta.index[(meta.disease=='asthma')&(meta.th2=='low')])]:
            s=welch(v[a],v[b]); rec.update({f'{comparison}_{k}':val for k,val in s.items()})
            lines.append({'gene':gene,'comparison':comparison,**s})
        stats_rows.append(rec)
    d=meta.copy()
    for gene,entrez in GENES.items():
        if entrez not in expr.index: continue
        d['y']=expr.loc[entrez,d.index]
        d['asthma_bin']=(d.disease=='asthma').astype(int)
        try:
            fit=smf.ols('y ~ asthma_bin + age + C(sex)',data=d).fit(cov_type='HC3')
            lines.append({'gene':gene,'comparison':'asthma_adjusted_age_sex','diff':fit.params['asthma_bin'],'p':fit.pvalues['asthma_bin'],'ci_low':fit.conf_int().loc['asthma_bin',0],'ci_high':fit.conf_int().loc['asthma_bin',1]})
        except Exception as e: print('adjusted model error',gene,e)
    allres=[]
    a,b=groups['asthma'],groups['normal']
    for probe,row in expr.iterrows():
        s=welch(row[a],row[b]); allres.append({'probe':probe,**s})
    allres=bh_frame(pd.DataFrame(allres))
    allres=allres.sort_values('p').reset_index(drop=True)
    allres.to_csv(OUT/'GSE67472_asthma_vs_normal_allprobes.csv',index=False)
    nos2=allres.index[allres.probe.astype(str)=='4843'][0]+1
    upres=allres[allres.log2FC>0].reset_index(drop=True)
    nos2_uprank=(upres.index[upres.probe.astype(str)=='4843'][0]+1) if (upres.probe.astype(str)=='4843').any() else None
    print('67472 NOS2 transcriptome rank p',nos2,'up rank',nos2_uprank,'FDR',allres.loc[allres.probe=='4843','q'].iloc[0])
    cor=[]
    for subset,idx in [('asthma',groups['asthma']),('normal',groups['normal'])]:
        for g1 in ['NOS2','NOS1','NOS3']:
            if GENES[g1] not in expr.index: continue
            for g2 in ['POSTN','SERPINB2','CLCA1','CCL26','MUC5AC','FOXJ1']:
                if GENES[g2] not in expr.index: continue
                x=expr.loc[GENES[g1],idx]; y=expr.loc[GENES[g2],idx]
                r,p=stats.spearmanr(x,y)
                cor.append({'subset':subset,'gene1':g1,'gene2':g2,'n':len(idx),'rho':r,'p':p})
    cor=bh_frame(pd.DataFrame(cor)); cor.to_csv(OUT/'GSE67472_spearman.csv',index=False)
    long=[]
    for sample in expr.columns:
        long.append({'sample':sample,**meta.loc[sample].to_dict(),**{g:expr.loc[e,sample] for g,e in GENES.items() if e in expr.index}})
    pd.DataFrame(long).to_csv(OUT/'GSE67472_sample_values.csv',index=False)
    pd.DataFrame(lines).to_csv(OUT/'GSE67472_target_tests.csv',index=False)
    print(pd.DataFrame(lines).query("gene in ['NOS1','NOS2','NOS3']")[['gene','comparison','diff','hedges_g','p','mannwhitney_p']].to_string(index=False))
    print('correlations asthma NOS2')
    print(pd.DataFrame(cor).query("subset=='asthma' and gene1=='NOS2'")[['gene2','rho','p','q']].to_string(index=False))
    return allres

def cohort_63142(expr,meta,ann):
    amap=ann.copy()
    target_probes={}
    aliases={'NOS2':['NOS2','NOS2A']}
    for gene,entrez in GENES.items():
        candidates=amap[amap.symbol.isin(aliases.get(gene,[gene]))]
        print('63142 candidates',gene,entrez,candidates[['probe','refseq','description']].drop_duplicates().to_dict('records')[:10])
        if len(candidates): target_probes[gene]=candidates.probe.iloc[0]
    print('63142 group counts',meta.disease.value_counts().to_dict(),'expr',expr.shape)
    lines=[]
    groups={g:meta.index[meta.disease==g] for g in meta.disease.unique()}
    for gene,probe in target_probes.items():
        v=expr.loc[probe]
        for comparison,a,b in [('asthma_all_vs_normal',meta.index[meta.disease!='normal'],groups['normal']),('mildmod_vs_normal',groups['mild-moderate asthma'],groups['normal']),('severe_vs_normal',groups['severe asthma'],groups['normal']),('severe_vs_mildmod',groups['severe asthma'],groups['mild-moderate asthma'])]:
            s=welch(v[a],v[b]); lines.append({'gene':gene,'probe':probe,'comparison':comparison,**s})
    d=meta.copy(); severity={'normal':0,'mild-moderate asthma':1,'severe asthma':2}
    d['severity']=d.disease.map(severity)
    for gene,probe in target_probes.items():
        rho,p=stats.spearmanr(d.severity,expr.loc[probe,d.index])
        lines.append({'gene':gene,'probe':probe,'comparison':'severity_spearman','rho':rho,'p':p,'n1':len(d)})
    res=pd.DataFrame(lines); res.to_csv(OUT/'GSE63142_target_tests.csv',index=False)
    long=[]
    for sample in expr.columns:
        long.append({'sample':sample,**meta.loc[sample].to_dict(),**{g:expr.loc[p,sample] for g,p in target_probes.items()}})
    pd.DataFrame(long).to_csv(OUT/'GSE63142_sample_values.csv',index=False)
    if len(res): print(res[res.gene.isin(['NOS1','NOS2','NOS3'])][['gene','comparison','diff','hedges_g','p','rho']].to_string(index=False))
    return res

if __name__=='__main__':
    expr,meta,acc=load_67472(); print('loaded',acc,expr.shape); cohort_67472(expr,meta)
    expr2,meta2,acc2,ann=load_63142(); print('loaded',acc2,expr2.shape); cohort_63142(expr2,meta2,ann)
