from pathlib import Path
import csv,json,re
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
ROOT=Path('/app/analysis'); DATA=ROOT/'data'; TAB=ROOT/'tables'; RES=ROOT/'results'
cmp=pd.read_csv(DATA/'PRISM_compounds.csv',dtype=str)
mask=cmp.apply(lambda r:r.str.contains('pemrametostat|GSK-?3326595|EPZ-?015938',case=False,regex=True,na=False).any(),axis=1)
hits=cmp[mask]
print('compound hits\n',hits.to_string(index=False))
ids=set(hits.IDs.dropna())
with (DATA/'PRISM_primary_matrix.csv').open(newline='') as f:
    header=next(csv.reader(f))
rows={}
with (DATA/'PRISM_primary_matrix.csv').open(newline='') as f:
    r=csv.reader(f); next(r)
    for row in r:
        if row and row[0] in ids:
            rows[row[0]]=row[1:]
print('matrix rows found',list(rows))
series={}
for rid,vals in rows.items():
    s=pd.to_numeric(pd.Series(vals,index=header[1:]),errors='coerce')
    series[rid]=s
pr=pd.DataFrame(series)
pr.columns=['PRISM_LFC_'+c for c in pr.columns]
pr.index.name='ModelID'
pr=pr.reset_index()
pr.to_csv(TAB/'prism_pemrametostat_by_model.csv',index=False)
b=pd.read_csv(TAB/'depmap_breast_integrated_final.csv')
b=b.merge(pr,on='ModelID',how='left')
lfc_cols=[c for c in b if c.startswith('PRISM_LFC_')]
b['PRISM_LFC']=b[lfc_cols].mean(axis=1) if len(lfc_cols)>1 else b[lfc_cols[0]]
b.to_csv(TAB/'depmap_breast_with_prism.csv',index=False)
d=b[b.PRISM_LFC.notna()].copy()
print('breast PRISM n',len(d),'ER+ n',int((d.ESR1>=3).sum()),'strict RB loss',int(d.RB1_strict_loss.sum()))
print(d[['CellLineName','ESR1','RB1','RB1_mut','RB1_cn_min','RB1_strict_loss','PRMT5_Effect','PRISM_LFC']].sort_values('PRISM_LFC').to_string(index=False))
summary={}
for label,data in [('all_breast_prism',d),('ERpos_prism',d[d.ESR1>=3]),('all_models_prism',d)]:
    if len(data):
        summary[label]={'n':len(data),'LFC_mean':data.PRISM_LFC.mean(),'LFC_median':data.PRISM_LFC.median(),'LFC_min':data.PRISM_LFC.min(),'LFC_max':data.PRISM_LFC.max()}
# correlation CRISPR and drug
z=d[['PRMT5_Effect','PRISM_LFC','ESR1','RB1','MKI67']].dropna()
if len(z)>=5:
    rho,p=stats.spearmanr(z.PRMT5_Effect,z.PRISM_LFC)
    pear,pp=stats.pearsonr(z.PRMT5_Effect,z.PRISM_LFC)
    summary['crispr_drug_spearman']={'n':len(z),'rho':rho,'p':p}
    summary['crispr_drug_pearson']={'n':len(z),'r':pear,'p':pp}
    print('CRISPR-drug Spearman',rho,p,'Pearson',pear,pp)
# Group and models
for label,mask2 in [('ERpos',d.ESR1>=3),('strict_RB_loss',d.RB1_strict_loss),('ERpos_RB1low',(d.ESR1>=3)&(d.RB1<d.loc[d.ESR1>=3,'RB1'].median()))]:
    a=d[mask2]; c=d[~mask2]
    print('\nGROUP',label,'case n',len(a),'control n',len(c))
    if len(a): print(a[['CellLineName','PRISM_LFC']].to_string(index=False))
    if len(a)>=2 and len(c)>=2:
        out={'case_n':len(a),'control_n':len(c),'case_mean':a.PRISM_LFC.mean(),'control_mean':c.PRISM_LFC.mean(),'delta':a.PRISM_LFC.mean()-c.PRISM_LFC.mean(),'welch_p':stats.ttest_ind(a.PRISM_LFC,c.PRISM_LFC,equal_var=False).pvalue,'mw_p':stats.mannwhitneyu(a.PRISM_LFC,c.PRISM_LFC,alternative='two-sided').pvalue}
        print(json.dumps(out,indent=2)); summary['group_'+label]=out
for name,formula,data in [
 ('prism_ESR1_RB1','PRISM_LFC ~ ESR1 + RB1',d[d.ESR1.notna()&d.RB1.notna()]),
 ('prism_ESR1xRB1','PRISM_LFC ~ ESR1 * RB1',d[d.ESR1.notna()&d.RB1.notna()]),
 ('prism_ERplus_RB1','PRISM_LFC ~ RB1',d[d.ESR1>=3]),
 ('prism_with_CRISPR','PRISM_LFC ~ PRMT5_Effect + ESR1 + RB1',d.dropna(subset=['PRMT5_Effect','ESR1','RB1'])),
]:
    if len(data)>=6:
        m=smf.ols(formula,data).fit(cov_type='HC3')
        tab=pd.DataFrame({'coef':m.params,'se':m.bse,'p':m.pvalues,'ci_low':m.conf_int()[0],'ci_high':m.conf_int()[1]})
        tab.to_csv(RES/f'prism_model_{name}.csv')
        print('\nMODEL',name,'n',len(data),'R2',m.rsquared); print(tab.to_string())
        summary['model_'+name]={'n':len(data),'r2':m.rsquared,'terms':tab.reset_index().rename(columns={'index':'term'}).to_dict('records')}
(RES/'prism_summary.json').write_text(json.dumps(summary,indent=2,default=float))
