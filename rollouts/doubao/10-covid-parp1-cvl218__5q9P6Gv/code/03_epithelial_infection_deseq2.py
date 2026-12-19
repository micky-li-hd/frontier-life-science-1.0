from pathlib import Path
import json, hashlib, warnings
import numpy as np, pandas as pd
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings('ignore')
ROOT=Path('/app'); OUT=ROOT/'analysis/tables'; LOG=ROOT/'analysis/logs'
counts=pd.read_csv(ROOT/'data/raw/GSE147507/GSE147507_RawReadCounts_Human.tsv',sep='\t',index_col=0)
counts=counts.loc[~counts.index.duplicated(keep='first')]
meta=pd.read_csv(ROOT/'data/raw/GSE147507/sample_metadata_full.tsv',sep='\t').set_index('sample_id')
assert all(c in meta.index for c in counts.columns)
meta=meta.loc[counts.columns]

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
series_ids=sorted(meta[(meta.condition=='Mock')].series.unique())
# Only series with a matched SARS-CoV-2 group.
series_ids=[s for s in series_ids if ((meta.series==s)&(meta.condition=='SARS-CoV-2')).sum()>=2]
print('series',series_ids,flush=True)
summary=[]; module_rows=[]; parp_rows=[]; all_res={}; normalized={}

def run_deseq(samples, condition_a, condition_b, tag):
    # condition_b is reference/control; condition_a is numerator.
    md=meta.loc[samples,['condition']].copy()
    md['condition']=md.condition.astype(str)
    cd=counts[samples].T.astype(int)
    dds=DeseqDataSet(counts=cd,metadata=md,design_factors='condition',ref_level=['condition',condition_b],refit_cooks=True,n_cpus=4)
    dds.deseq2()
    ds=DeseqStats(dds,contrast=('condition',condition_a,condition_b),n_cpus=4)
    ds.summary()
    res=ds.results_df.copy(); res.index.name='gene'
    res.to_csv(OUT/f'GSE147507_{tag}_DESeq2.csv')
    norm=pd.DataFrame(dds.layers['normed_counts'].T,index=dds.var_names,columns=dds.obs_names)
    return res,norm

for s in series_ids:
    samples=meta[(meta.series==s)&meta.condition.isin(['Mock','SARS-CoV-2'])].index.tolist()
    cell=meta.loc[samples,'cell_tissue'].iloc[0]
    print('running',s,cell,len(samples),flush=True)
    res,norm=run_deseq(samples,'SARS-CoV-2','Mock',s)
    all_res[s]=res; normalized[s]=norm
    if 'PARP1' in res.index:
        row=res.loc['PARP1'].to_dict(); row.update({'series':s,'cell':cell,'n_mock':int((meta.loc[samples,'condition']=='Mock').sum()),'n_infected':int((meta.loc[samples,'condition']=='SARS-CoV-2').sum())}); parp_rows.append(row)
    logn=np.log2(norm+1)
    z=logn.sub(logn.mean(axis=1),axis=0).div(logn.std(axis=1).replace(0,np.nan),axis=0)
    infected=meta.loc[samples,'condition']=='SARS-CoV-2'
    for module,genes in modules.items():
        use=[g for g in genes if g in z.index]
        score=z.loc[use].mean(axis=0)
        a=score[infected.to_numpy()]; b=score[(~infected).to_numpy()]
        tt=stats.ttest_ind(a,b,equal_var=False)
        va=a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b)
        se=np.sqrt(va); diff=a.mean()-b.mean()
        dfwelch=va**2/((a.var(ddof=1)/len(a))**2/(len(a)-1)+(b.var(ddof=1)/len(b))**2/(len(b)-1))
        ci=stats.t.ppf(.975,dfwelch)*se
        module_rows.append({'series':s,'cell':cell,'module':module,'n_genes':len(use),'effect_z':diff,'se':se,'ci_low':diff-ci,'ci_high':diff+ci,'p':tt.pvalue,'mean_infected_z':a.mean(),'mean_mock_z':b.mean()})

# Ruxolitinib perturbation in Series16: infected+rux vs infected.
s='Series16'
samples=meta[(meta.series==s)&meta.condition.isin(['Mock','SARS-CoV-2','SARS-CoV-2_Rux'])].index.tolist()
print('running',s,'ruxolitinib contrast',len(samples),flush=True)
rux_res,rux_norm=run_deseq(samples,'SARS-CoV-2_Rux','SARS-CoV-2','Series16_Rux_vs_infected')
if 'PARP1' in rux_res.index:
    row=rux_res.loc['PARP1'].to_dict(); row.update({'comparison':'SARS-CoV-2_Rux vs SARS-CoV-2'}); print('RUZ PARP1',row,flush=True)
rux_res.to_csv(OUT/'GSE147507_Series16_Rux_vs_infected_DESeq2.csv')

parp=pd.DataFrame(parp_rows); parp.to_csv(OUT/'GSE147507_PARP1_by_series.csv',index=False)
mods=pd.DataFrame(module_rows); mods['fdr_within_series']=mods.groupby('series').p.transform(lambda p: pd.Series(p).sort_values().rank(method='first').to_numpy()) if False else np.nan
# BH within each series.
def bh(p):
 p=np.asarray(p,float); n=len(p); o=np.argsort(p); q=np.empty(n); r=p[o]*n/np.arange(1,n+1); r=np.minimum.accumulate(r[::-1])[::-1]; q[o]=np.minimum(r,1); return q
mods['fdr_within_series']=mods.groupby('series').p.transform(bh)
mods.to_csv(OUT/'GSE147507_modules_by_series.csv',index=False)

# Inverse-variance meta-analysis of DESeq2 PARP1 log2 fold changes; random effects by DerSimonian-Laird.
def meta_analysis(effects,ses):
    y=np.asarray(effects,float); v=np.asarray(ses,float)**2
    good=np.isfinite(y)&np.isfinite(v)&(v>0); y=y[good]; v=v[good]
    w=1/v; fixed=(w*y).sum()/w.sum(); Q=(w*(y-fixed)**2).sum(); df=len(y)-1
    c=w.sum()-(w**2).sum()/w.sum(); tau2=max(0,(Q-df)/c) if c>0 else 0
    wr=1/(v+tau2); random=(wr*y).sum()/wr.sum(); se=np.sqrt(1/wr.sum()); p=2*stats.norm.sf(abs(random/se))
    return {'k':len(y),'fixed_effect':fixed,'random_effect':random,'se':se,'p':p,'ci_low':random-1.96*se,'ci_high':random+1.96*se,'Q':Q,'Q_df':df,'Q_p':stats.chi2.sf(Q,df),'tau2':tau2}
parp_meta=meta_analysis(parp.log2FoldChange,parp.lfcSE)
module_meta=[]
for module in modules:
    d=mods[mods.module==module]
    # Welch effects and SE in z units.
    mm=meta_analysis(d.effect_z,d.se)
    mm['module']=module; mm['n_positive_series']=int((d.effect_z>0).sum()); mm['n_series']=len(d); module_meta.append(mm)
module_meta=pd.DataFrame(module_meta); module_meta['fdr_modules']=bh(module_meta.p); module_meta.to_csv(OUT/'GSE147507_module_meta_analysis.csv',index=False)
rux_parp=rux_res.loc['PARP1'].to_dict() if 'PARP1' in rux_res.index else {}
provenance={'counts_shape':list(counts.shape),'series':series_ids,'sha256':{f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ['data/raw/GSE147507/GSE147507_RawReadCounts_Human.tsv','data/raw/GSE147507/sample_metadata_full.tsv']},'rux_PARP1':rux_parp}
(LOG/'GSE147507_results.json').write_text(json.dumps({'PARP1_meta':parp_meta,'provenance':provenance},indent=2,default=str))
print('\nPARP1 by series'); print(parp[['series','cell','n_mock','n_infected','log2FoldChange','lfcSE','pvalue','padj']].to_string(index=False))
print('PARP1 meta',parp_meta)
print('\nModule random-effects'); print(module_meta[['module','random_effect','ci_low','ci_high','p','fdr_modules','n_positive_series','n_series']].to_string(index=False))
print('\nRux PARP1',rux_parp)
