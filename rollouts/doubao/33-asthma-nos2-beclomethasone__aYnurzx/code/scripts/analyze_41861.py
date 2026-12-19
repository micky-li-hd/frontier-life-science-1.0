#!/usr/bin/env python3
import csv, zipfile, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
ROOT=Path('/app'); RAW=ROOT/'data/raw/geo'; OUT=ROOT/'analysis/tables'
GENES={'NOS1':'4842','NOS2':'4843','NOS3':'4846','POSTN':'10631','SERPINB2':'5055','CLCA1':'117949','CCL26':'10344','MUC5AC':'4586','FOXJ1':'2302'}

def annotation():
    rows=[]; active=False; idx={}
    with open(RAW/'A-AFFY-44.adf.txt',errors='replace') as f:
        for line in f:
            if line.startswith('Composite Element Name\t'):
                h=line.rstrip('\n').split('\t'); idx={v:i for i,v in enumerate(h)}; active=True; continue
            if not active or line.startswith('['): continue
            fields=line.rstrip('\n').split('\t')
            if len(fields)<2: continue
            def get(name):
                i=idx.get(name,-1); return fields[i] if 0<=i<len(fields) else ''
            rows.append({'probe':fields[0],'entrez':get('Composite Element Database Entry[locus]'),'refseq':get('Composite Element Database Entry[refseq]'),'ensembl':get('Composite Element Database Entry[ensembl]')})
    return pd.DataFrame(rows).drop_duplicates('probe')

def hedges(x,y):
    nx,ny=len(x),len(y); sp=np.sqrt(((nx-1)*x.var(ddof=1)+(ny-1)*y.var(ddof=1))/(nx+ny-2))
    d=(x.mean()-y.mean())/sp if sp>0 else np.nan
    return d*(1-3/(4*(nx+ny)-9))

def compare(v,a,b):
    x=v.loc[a].dropna().astype(float); y=v.loc[b].dropna().astype(float)
    t,p=stats.ttest_ind(x,y,equal_var=False)
    return dict(n1=len(x),n0=len(y),mean1=x.mean(),mean0=y.mean(),diff=x.mean()-y.mean(),hedges_g=hedges(x,y),p=p,mannwhitney_p=stats.mannwhitneyu(x,y,alternative='two-sided').pvalue)

def main():
    acc='E-GEOD-41861'
    rows=list(csv.DictReader(open(RAW/f'{acc}.sdrf.txt'),delimiter='\t'))
    smeta={}
    for r in rows:
        smeta[r['Derived Array Data File']]={'gsm':r['Source Name'].split()[0],'subject':r['Comment [Sample_title]'],'disease':r['Characteristics [disease]'],'tissue':r['Characteristics [organism part]'],'severity':r['Characteristics [severity]'],'sex':r['Characteristics [Sex]'],'age':pd.to_numeric(r['Characteristics [age]'],errors='coerce'),'cel':r['Array Data File']}
    z=zipfile.ZipFile(RAW/f'{acc}.processed.1.zip')
    series={}
    for name in z.namelist():
        with z.open(name) as f: d=pd.read_csv(f,sep='\t')
        series[name]=d.set_index('ID_REF')['VALUE']
    expr=pd.DataFrame(series)
    meta=pd.DataFrame([smeta[c] for c in expr.columns],index=expr.columns)
    ann=annotation(); ann.to_csv(OUT/'affy_u133plus2_annotation.csv',index=False)
    print('expr',expr.shape,'ann',ann.shape)
    print(pd.crosstab(meta.tissue,[meta.disease,meta.severity]).to_string())
    all_tests=[]; sample_long=[]
    for tissue in meta.tissue.unique():
        idx=meta.index[meta.tissue==tissue]
        ast=idx[meta.loc[idx,'disease']=='asthma']; ctl=idx[meta.loc[idx,'disease']=='control']
        mild=idx[meta.loc[idx,'severity']=='Mild']; mod=idx[meta.loc[idx,'severity']=='Moderate']; sev=idx[meta.loc[idx,'severity']=='Severe']
        print('\nTISSUE',tissue,'n',len(idx),'asthma',len(ast),'control',len(ctl),'severities',meta.loc[ast,'severity'].value_counts().to_dict())
        for gene,entrez in GENES.items():
            probes=ann.loc[ann.entrez==entrez,'probe'].tolist()
            probes=[p for p in probes if p in expr.index]
            if not probes: print('missing',gene); continue
            means=expr.loc[probes,idx].mean(axis=1).sort_values(ascending=False)
            primary=means.index[0]
            for probe in probes:
                v=expr.loc[probe]
                for comparison,a,b in [('asthma_vs_control',ast,ctl),('mild_vs_control',mild,ctl),('moderate_vs_control',mod,ctl),('severe_vs_control',sev,ctl),('severe_vs_mildmoderate',sev,idx[meta.loc[idx,'severity'].isin(['Mild','Moderate'])]),('moderate_vs_mild',mod,mild)]:
                    if len(a)<2 or len(b)<2: continue
                    rec={'tissue':tissue,'gene':gene,'entrez':entrez,'probe':probe,'primary':probe==primary,'comparison':comparison,**compare(v,a,b)}
                    all_tests.append(rec)
            sevmap={'Mild':0,'Moderate':1,'Severe':2}
            sv=meta.loc[ast,'severity'].map(sevmap)
            rho,p=stats.spearmanr(sv,expr.loc[primary,ast])
            all_tests.append({'tissue':tissue,'gene':gene,'entrez':entrez,'probe':primary,'primary':True,'comparison':'within_asthma_severity_spearman','rho':rho,'p':p,'n1':len(ast)})
            d=meta.loc[idx].copy(); d['y']=expr.loc[primary,idx]; d['asthma_bin']=(d.disease=='asthma').astype(int)
            try:
                fit=smf.ols('y ~ asthma_bin + age + C(sex)',data=d).fit(cov_type='HC3')
                all_tests.append({'tissue':tissue,'gene':gene,'entrez':entrez,'probe':primary,'primary':True,'comparison':'asthma_adjusted_age_sex','diff':fit.params['asthma_bin'],'p':fit.pvalues['asthma_bin'],'ci_low':fit.conf_int().loc['asthma_bin',0],'ci_high':fit.conf_int().loc['asthma_bin',1]})
            except Exception as e: print('model fail',tissue,gene,e)
        for g1 in ['NOS1','NOS2','NOS3']:
            e1=GENES[g1]; p1=ann.loc[(ann.entrez==e1)&(ann.probe.isin(expr.index)),'probe']
            if not len(p1): continue
            p1=expr.loc[p1,ast].mean(axis=1).idxmax()
            for g2 in ['POSTN','SERPINB2','CLCA1','CCL26','MUC5AC','FOXJ1']:
                e2=GENES[g2]; ps=ann.loc[(ann.entrez==e2)&(ann.probe.isin(expr.index)),'probe']
                if not len(ps): continue
                p2=expr.loc[ps,ast].mean(axis=1).idxmax()
                rho,p=stats.spearmanr(expr.loc[p1,ast],expr.loc[p2,ast])
                all_tests.append({'tissue':tissue,'gene':g1,'comparison':f'correlation_{g2}_asthma','probe':p1,'gene2':g2,'rho':rho,'p':p,'n1':len(ast)})
        for sample in idx:
            rec={'sample':sample,**meta.loc[sample].to_dict()}
            for gene,entrez in GENES.items():
                ps=ann.loc[(ann.entrez==entrez)&(ann.probe.isin(expr.index)),'probe']
                if len(ps):
                    primary=expr.loc[ps,idx].mean(axis=1).idxmax(); rec[gene]=expr.loc[primary,sample]
            sample_long.append(rec)
        A=expr.loc[:,ast].to_numpy(float); B=expr.loc[:,ctl].to_numpy(float)
        ma=A.mean(1); mb=B.mean(1); va=A.var(1,ddof=1); vb=B.var(1,ddof=1); na=A.shape[1]; nb=B.shape[1]
        se=np.sqrt(va/na+vb/nb); t=(ma-mb)/se
        df=(va/na+vb/nb)**2/((va/na)**2/(na-1)+(vb/nb)**2/(nb-1))
        p=2*stats.t.sf(np.abs(t),df)
        q=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
        global_res=pd.DataFrame({'probe':expr.index,'diff':ma-mb,'t':t,'p':p,'q':q}).sort_values('p').reset_index(drop=True)
        global_res['rank_p']=np.arange(1,len(global_res)+1)
        global_res.to_csv(OUT/f'GSE41861_{tissue.split()[0].lower()}_asthma_allprobes.csv',index=False)
        nos=global_res.merge(ann[['probe','entrez']],on='probe',how='left')
        print('global NOS2 probes')
        print(nos[nos.entrez=='4843'][['probe','diff','p','q','rank_p']].to_string(index=False))
    tests=pd.DataFrame(all_tests)
    tests['q_within_tissue_comparison']=np.nan
    for (tissue,comp),idx2 in tests.groupby(['tissue','comparison']).groups.items():
        pos=tests.index.get_indexer(idx2)
        vals=tests.loc[idx2,'p']
        tests.loc[idx2,'q_within_tissue_comparison']=multipletests(vals.fillna(1),method='fdr_bh')[1]
    tests.to_csv(OUT/'GSE41861_target_tests.csv',index=False)
    pd.DataFrame(sample_long).to_csv(OUT/'GSE41861_sample_values.csv',index=False)
    show=tests[(tests.primary)&tests.gene.isin(['NOS1','NOS2','NOS3'])&tests.comparison.isin(['asthma_vs_control','mild_vs_control','moderate_vs_control','severe_vs_control','severe_vs_mildmoderate','within_asthma_severity_spearman','asthma_adjusted_age_sex'])]
    print('\nPRIMARY TARGET RESULTS')
    print(show[['tissue','gene','comparison','probe','diff','hedges_g','p','q_within_tissue_comparison','rho','ci_low','ci_high']].to_string(index=False))
    print('\nNOS2 PROBE SENSITIVITY')
    print(tests[(tests.gene=='NOS2')&tests.comparison.isin(['asthma_vs_control','severe_vs_mildmoderate'])][['tissue','probe','primary','comparison','diff','p']].to_string(index=False))
if __name__=='__main__': main()
