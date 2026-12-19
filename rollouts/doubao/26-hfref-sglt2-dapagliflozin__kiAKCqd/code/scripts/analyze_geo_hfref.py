import pandas as pd, numpy as np, gzip, re
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

p='/app/data/raw/geo/GSE161472_series_matrix.txt.gz'
rows={}
with gzip.open(p,'rt',errors='replace') as f:
    for line in f:
        if line.startswith('!Sample_'):
            key=line.split('\t',1)[0]
            vals=re.findall(r'"([^"]*)"',line.rstrip())
            rows.setdefault(key,[]).append(vals)
titles=rows['!Sample_title'][0]
gsm=rows['!Sample_geo_accession'][0]
disease=None
for vals in rows['!Sample_characteristics_ch1']:
    if all(v.startswith('disease state:') for v in vals):
        disease=[v.split(':',1)[1].strip() for v in vals]
assert disease and len(disease)==len(titles)
meta=pd.DataFrame({'sample':titles,'gsm':gsm,'disease':disease})
meta['chamber']=meta['sample'].str.extract(r'_(LV|RV|LA|RA)$')[0]
meta['subject']=meta['sample'].str.extract(r'^(NF_\d+|HFrEF_\d+)_')[0]
for vals in rows['!Sample_characteristics_ch1']:
    if all(':' in v for v in vals):
        key=vals[0].split(':',1)[0].strip()
        if key=='age': meta['age']=[float(v.split(':',1)[1]) for v in vals]
        if key=='gender': meta['sex']=[v.split(':',1)[1].strip() for v in vals]
meta.to_csv('/app/analysis/tables/GSE161472_sample_metadata.tsv',sep='\t',index=False)

expr=pd.read_csv('/app/data/raw/geo/GSE161472_FPKM.txt.gz',sep='\t',quotechar='"',index_col=0)
print('matrix shape',expr.shape,'columns match',list(expr.columns)==titles,flush=True)
targets=['SLC5A2','SLC5A1','NPPA','NPPB','MYH6','MYH7','ACTA1','GAPDH','SLC2A1','SLC2A4']
summary=[]
for gene in targets:
    hits=[x for x in expr.index if x==gene or x.startswith(gene+'_')]
    print('ROWS',gene,hits[:10],flush=True)
    for row in hits:
        for chamber in ['LV','RV','LA','RA']:
            for dis in ['NF','HFrEF']:
                ss=meta[(meta.chamber==chamber)&(meta.disease==dis)]['sample']
                vals=pd.to_numeric(expr.loc[row,ss],errors='coerce').astype(float)
                rec={'gene':gene,'row':row,'chamber':chamber,'disease':dis,'n':int(vals.notna().sum()),
                     'median_fpkm':vals.median(),'mean_fpkm':vals.mean(),'detected_gt0':int((vals>0).sum()),'max_fpkm':vals.max()}
                summary.append(rec)
                print('SUMMARY',row,chamber,dis,'n',rec['n'],'median',rec['median_fpkm'],'mean',rec['mean_fpkm'],
                      'detected',rec['detected_gt0'],'max',rec['max_fpkm'],flush=True)
pd.DataFrame(summary).to_csv('/app/analysis/tables/GSE161472_target_expression_by_chamber.tsv',sep='\t',index=False)

lv=meta[meta.chamber=='LV']
nf=lv[lv.disease=='NF']['sample'].tolist(); hf=lv[lv.disease=='HFrEF']['sample'].tolist()
print('LV n NF/HFrEF',len(nf),len(hf),flush=True)
a=expr[nf].apply(pd.to_numeric,errors='coerce').to_numpy(float)
b=expr[hf].apply(pd.to_numeric,errors='coerce').to_numpy(float)
la=np.log2(a+0.1); lb=np.log2(b+0.1)
# Welch t vectorized; genes with finite variance and enough observations
na=np.sum(np.isfinite(la),axis=1); nb=np.sum(np.isfinite(lb),axis=1)
ma=np.nanmean(la,axis=1); mb=np.nanmean(lb,axis=1)
va=np.nanvar(la,axis=1,ddof=1); vb=np.nanvar(lb,axis=1,ddof=1)
se2=va/na+vb/nb
tstat=(mb-ma)/np.sqrt(se2)
df=(se2**2)/((va/na)**2/(na-1)+(vb/nb)**2/(nb-1))
p=2*stats.t.sf(np.abs(tstat),df)
valid=(na>=3)&(nb>=3)&np.isfinite(p)&(se2>0)
q=np.full(len(p),np.nan); q[valid]=multipletests(p[valid],method='fdr_bh')[1]
res=pd.DataFrame({'row':expr.index,'nf_n':na,'hf_n':nb,'nf_median_fpkm':np.nanmedian(a,axis=1),
                  'hf_median_fpkm':np.nanmedian(b,axis=1),'nf_mean_fpkm':np.nanmean(a,axis=1),
                  'hf_mean_fpkm':np.nanmean(b,axis=1),'nf_detected_gt0':np.nansum(a>0,axis=1),
                  'hf_detected_gt0':np.nansum(b>0,axis=1),'log2fc_means_logscale':mb-ma,
                  'welch_t':tstat,'welch_df':df,'welch_p':p,'welch_q':q})
# Mann-Whitney only selected rows
mw=[]
for row in expr.index:
    if row in targets:
        av=pd.to_numeric(expr.loc[row,nf],errors='coerce').dropna(); bv=pd.to_numeric(expr.loc[row,hf],errors='coerce').dropna()
        mw.append((row,stats.mannwhitneyu(bv,av,alternative='two-sided').pvalue))
mwdf=pd.DataFrame(mw,columns=['row','mw_p'])
res=res.merge(mwdf,on='row',how='left')
res.sort_values('welch_p').to_csv('/app/analysis/tables/GSE161472_LV_all_rows_tests.tsv',sep='\t',index=False)
for gene in targets:
    print('TEST',gene,flush=True)
    print(res[res.row.str.startswith(gene)].to_string(index=False),flush=True)
print('Top 15 by Welch p',flush=True)
print(res.sort_values('welch_p').head(15)[['row','nf_median_fpkm','hf_median_fpkm','log2fc_means_logscale','welch_p','welch_q']].to_string(index=False),flush=True)

lvm=meta[meta.chamber=='LV'].copy(); lvm['hf']=(lvm.disease=='HFrEF').astype(int); lvm['male']=(lvm.sex=='Male').astype(int)
print('LV metadata',flush=True)
print(lvm.groupby('disease').agg(n=('sample','size'),age_mean=('age','mean'),male=('male','sum')).to_string(),flush=True)
adj=[]
for gene in targets:
    hits=[x for x in expr.index if x==gene or x.startswith(gene+'_')]
    for row in hits[:1]:
        y=np.log2(pd.to_numeric(expr.loc[row,lvm['sample']],errors='coerce').astype(float).to_numpy()+0.1)
        X=sm.add_constant(lvm[['hf','age','male']].astype(float))
        fit=sm.OLS(y,X).fit(cov_type='HC3')
        rec={'row':row,'beta_HF_log2':fit.params.get('hf'),'se_HF_HC3':fit.bse.get('hf'),
             'p_HF_HC3':fit.pvalues.get('hf'),'n':int(fit.nobs)}
        adj.append(rec)
        print('ADJ',row,rec,flush=True)
pd.DataFrame(adj).to_csv('/app/analysis/tables/GSE161472_LV_adjusted_models.tsv',sep='\t',index=False)
