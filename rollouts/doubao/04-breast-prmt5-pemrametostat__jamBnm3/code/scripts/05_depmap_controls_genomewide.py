from pathlib import Path
import csv,json,re
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

ROOT=Path('/app/analysis'); DATA=ROOT/'data'; TAB=ROOT/'tables'; RES=ROOT/'results'
b=pd.read_csv(TAB/'depmap_breast_integrated.csv')
b=b.rename(columns={'PRMT5_effect':'PRMT5_Effect','RB1_effect':'RB1_Effect','MTAP_effect':'MTAP_Effect','CDKN2A_effect':'CDKN2A_Effect'})
# Add segment-loss status for the selected profile.
profiles=pd.read_csv(DATA/'OmicsProfiles.csv')
profiles=profiles[profiles.Datatype.isin(['wgs','wes'])].copy(); profiles['rank']=profiles.Datatype.map({'wgs':0,'wes':1})
profiles=profiles.sort_values(['ModelID','rank','ProfileID']).drop_duplicates('ModelID',keep='first')
seg=pd.read_csv(DATA/'OmicsCNSegmentsProfile.csv').merge(profiles[['ProfileID','ModelID']],on='ProfileID')
rb=seg[(seg.Chromosome.astype(str)=='13')&(seg.End>=48303751)&(seg.Start<=48481890)].copy()
rb['overlap']=np.minimum(rb.End,48481890)-np.maximum(rb.Start,48303751)+1
rb=rb[rb.overlap>0]
status=rb.groupby('ModelID').agg(RB1_any_relative_loss=('Status',lambda x:bool((x=='-').any())),RB1_any_gain=('Status',lambda x:bool((x=='+').any()))).reset_index()
b=b.merge(status,on='ModelID',how='left')
b['RB1_strict_loss']=(b.RB1_mut>=1)|(b.RB1_cn_min<=0.20)
b['ERpos']=b.ESR1>=3.0
b['MTAP_low']=b.MTAP<1.0
b.to_csv(TAB/'depmap_breast_integrated_final.csv',index=False)

# Extract control-gene columns and PRMT5 across all screened models.
ce=pd.read_csv(DATA/'AchillesCommonEssentialControls.csv').Gene.tolist()
ne=pd.read_csv(DATA/'AchillesNonessentialControls.csv').Gene.tolist()
with (DATA/'CRISPRGeneEffect.csv').open(newline='') as f: header=next(csv.reader(f))
hset=set(header)
ce=[c for c in ce if c in hset]; ne=[c for c in ne if c in hset]
want=list(dict.fromkeys(ce+ne+[c for c in header if c.startswith(('PRMT5 (','RB1 ('))]))
idx=[0]+[header.index(c) for c in want]
eff=pd.read_csv(DATA/'CRISPRGeneEffect.csv',usecols=idx)
eff=eff.rename(columns={eff.columns[0]:'ModelID'})
prmt5_col=[c for c in eff.columns if c.startswith('PRMT5 (')][0]
rb1_col=[c for c in eff.columns if c.startswith('RB1 (')][0]
eff=eff.rename(columns={prmt5_col:'PRMT5_all',rb1_col:'RB1_all'})
ce_cols=[c for c in ce if c in eff.columns]; ne_cols=[c for c in ne if c in eff.columns]
eff['CE_median']=eff[ce_cols].median(axis=1)
eff['NE_median']=eff[ne_cols].median(axis=1)
eff['PRMT5_essential_scale']=(eff.PRMT5_all-eff.NE_median)/(eff.CE_median-eff.NE_median)
model=pd.read_csv(DATA/'DepMap24Q2_Model.csv')
ea=eff.merge(model[['ModelID','CellLineName','OncotreeLineage','OncotreePrimaryDisease']],on='ModelID',how='left')
ea.to_csv(TAB/'depmap_prmt5_controls_all_models.csv',index=False)
bea=ea[ea.OncotreeLineage=='Breast']
summary={
 'n_all_screened':int(ea.PRMT5_all.notna().sum()),
 'n_breast_screened':int(bea.PRMT5_all.notna().sum()),
 'all_prmt5_effect_quantiles':ea.PRMT5_all.quantile([0,.05,.25,.5,.75,.95,1]).to_dict(),
 'breast_prmt5_effect_quantiles':bea.PRMT5_all.quantile([0,.05,.25,.5,.75,.95,1]).to_dict(),
 'all_fraction_effect_lt_minus_0.5':float((ea.PRMT5_all<-.5).mean()),
 'all_fraction_effect_lt_minus_1':float((ea.PRMT5_all<-1).mean()),
 'breast_fraction_effect_lt_minus_0.5':float((bea.PRMT5_all<-.5).mean()),
 'breast_fraction_effect_lt_minus_1':float((bea.PRMT5_all<-1).mean()),
 'all_prmt5_essential_scale_median':float(ea.PRMT5_essential_scale.median()),
 'breast_prmt5_essential_scale_median':float(bea.PRMT5_essential_scale.median()),
 'ce_control_n':len(ce_cols),'ne_control_n':len(ne_cols)
}
(RES/'depmap_prmt5_global_summary.json').write_text(json.dumps(summary,indent=2))
print('GLOBAL',json.dumps(summary,indent=2))

e=b[b.PRMT5_Effect.notna() & b.ESR1.notna()].copy()
er=e[e.ERpos].copy()
print('\nER+ n',len(er),'strict RB1 loss',int(er.RB1_strict_loss.sum()),'any relative RB1 segment loss',int(er.RB1_any_relative_loss.fillna(False).sum()))
print('ER+ lines with any relative loss',er.loc[er.RB1_any_relative_loss.fillna(False),['CellLineName','RB1','RB1_cn_min','PRMT5_Effect']].to_string(index=False))
print('All breast strict RB1 loss among screened:')
print(e.loc[e.RB1_strict_loss,['CellLineName','ESR1','ERpos','RB1','RB1_mut','RB1_cn_min','PRMT5_Effect']].to_string(index=False))

# Primary continuous models with robust SE.
models={}
for name,formula,data in [
 ('all_breast_additive','PRMT5_Effect ~ ESR1 + RB1',e),
 ('all_breast_interaction','PRMT5_Effect ~ ESR1 * RB1',e),
 ('ERplus_RB1_continuous','PRMT5_Effect ~ RB1',er),
 ('ERplus_multivariable','PRMT5_Effect ~ RB1 + MTAP_low + PRMT5 + MKI67',er),
 ('all_breast_MTAP_adjusted','PRMT5_Effect ~ ESR1 + RB1 + MTAP_low + PRMT5 + MKI67',e),
]:
    m=smf.ols(formula,data).fit(cov_type='HC3')
    tab=pd.DataFrame({'coef':m.params,'se_HC3':m.bse,'p':m.pvalues,'ci_low':m.conf_int()[0],'ci_high':m.conf_int()[1]})
    tab.to_csv(RES/f'depmap_model_{name}.csv')
    models[name]={'n':int(m.nobs),'r2':float(m.rsquared),'terms':tab.reset_index().rename(columns={'index':'term'}).to_dict('records')}
    print('\nMODEL',name,'n',m.nobs,'R2',round(m.rsquared,3)); print(tab.to_string())

# Group tests for broad relative loss and median-low RB1 in ER+.
er['RB1_low_median']=er.RB1<er.RB1.median()
for label,mask in [('ERplus_RB1_low_median',er.RB1_low_median),('ERplus_any_relative_loss',er.RB1_any_relative_loss.fillna(False)),('all_strict_RB1_loss',e.RB1_strict_loss)]:
    data=er if label.startswith('ERplus') else e
    a=data.loc[mask,'PRMT5_Effect']; c=data.loc[~mask,'PRMT5_Effect']
    if len(a)>=2 and len(c)>=2:
        out={'comparison':label,'n_case':len(a),'n_control':len(c),'mean_case':a.mean(),'mean_control':c.mean(),'delta_case_minus_control':a.mean()-c.mean(),'welch_p':stats.ttest_ind(a,c,equal_var=False).pvalue,'mannwhitney_p':stats.mannwhitneyu(a,c,alternative='two-sided').pvalue}
        print('\nGROUP',json.dumps(out,indent=2))
        (RES/f'depmap_group_{label}.json').write_text(json.dumps(out,indent=2))

# Genome-wide effects for the 47 expression+CRISPR breast models, streamed in chunks.
ids=set(e.ModelID)
parts=[]
for chunk in pd.read_csv(DATA/'CRISPRGeneEffect.csv',chunksize=40):
    chunk=chunk.rename(columns={chunk.columns[0]:'ModelID'})
    z=chunk[chunk.ModelID.isin(ids)]
    if len(z): parts.append(z)
gw=pd.concat(parts,ignore_index=True)
gw.to_csv(TAB/'depmap_breast47_genewise_effects.csv',index=False)
print('\nGenome-wide matrix',gw.shape)
gene_cols=[c for c in gw.columns if c!='ModelID']
# ER+ median-low contrast, low minus high; more negative means stronger in RB1-low.
er_ids=set(er.ModelID)
low_ids=set(er.loc[er.RB1_low_median,'ModelID']); high_ids=er_ids-low_ids
rows=[]
for c in gene_cols:
    gene=c.split(' (')[0]
    x=gw.loc[gw.ModelID.isin(low_ids),c].astype(float).values
    y=gw.loc[gw.ModelID.isin(high_ids),c].astype(float).values
    if np.isfinite(x).sum()<3 or np.isfinite(y).sum()<3: continue
    t,p=stats.ttest_ind(x,y,equal_var=False,nan_policy='omit')
    rows.append((gene,c,float(np.nanmean(x)-np.nanmean(y)),float(t),float(p)))
gwr=pd.DataFrame(rows,columns=['gene','column','delta_RB1low_minus_high','t','p'])
p=gwr.p.values; order=np.argsort(p); q=np.empty_like(p); ranked=p[order]*len(p)/np.arange(1,len(p)+1); ranked=np.minimum.accumulate(ranked[::-1])[::-1]; q[order]=np.minimum(ranked,1); gwr['q_BH']=q
gwr=gwr.sort_values('p')
gwr.to_csv(RES/'depmap_genomewide_ERplus_RB1low_vs_high.csv',index=False)
pr=gwr[gwr.gene=='PRMT5'].iloc[0]
rank_delta=int((gwr.delta_RB1low_minus_high<pr.delta_RB1low_minus_high).sum()+1)
rank_p=int((gwr.p<pr.p).sum()+1)
print('GENOME ER+ RB1-low genes tested',len(gwr),'FDR<0.05',int((gwr.q_BH<.05).sum()))
print('PRMT5',pr.to_dict(),'rank_more_negative_delta',rank_delta,'rank_p',rank_p)
print('top 10'); print(gwr.head(10)[['gene','delta_RB1low_minus_high','t','p','q_BH']].to_string(index=False))
(RES/'depmap_prmt5_genomewide_rank.json').write_text(json.dumps({'n_genes':len(gwr),'prmt5':pr.to_dict(),'rank_more_negative_delta':rank_delta,'rank_p':rank_p,'n_fdr_0.05':int((gwr.q_BH<.05).sum())},indent=2,default=float))
