#!/usr/bin/env python3
import json, math
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
T=Path('/app/analysis/tables')
res={}
effects=[]
for cohort,file,comparison in [
 ('GSE67472','GSE67472_target_tests.csv','asthma_vs_normal'),
 ('GSE63142','GSE63142_target_tests.csv','asthma_all_vs_normal'),
 ('GSE4302','GSE4302_target_tests.csv','baseline_asthma_vs_healthy')]:
 d=pd.read_csv(T/file)
 if cohort=='GSE67472':r=d[(d.gene=='NOS2')&(d.comparison==comparison)].iloc[0]
 elif cohort=='GSE63142':r=d[(d.gene=='NOS2')&(d.comparison==comparison)].iloc[0]
 else:r=d[(d.gene=='NOS2')&(d.comparison==comparison)&(d.primary==True)].iloc[0]
 n1=int(r.n1);n0=int(r.n0);g=float(r.hedges_g)
 var=(n1+n0)/(n1*n0)+g*g/(2*(n1+n0-2));se=math.sqrt(var)
 effects.append({'cohort':cohort,'asthma_n':n1,'control_n':n0,'log2_difference':float(r['diff']),'hedges_g':g,'g_se':se,'p':float(r.p)})
res['disease_effects']=effects
def meta_analyse(effect_subset):
    yi=np.array([e['hedges_g'] for e in effect_subset]);vi=np.array([e['g_se']**2 for e in effect_subset]);wi=1/vi
    fixed=float(np.sum(wi*yi)/sum(wi));Q=float(np.sum(wi*(yi-fixed)**2));df=len(yi)-1
    tau2=max(0.0,(Q-df)/(sum(wi)-float(np.sum(wi*wi)/sum(wi))))
    wr=1/(vi+tau2);pooled=float(sum(wr*yi)/sum(wr));se=math.sqrt(1/sum(wr));z=pooled/se
    return {'k':len(yi),'total_asthma_n':sum(e['asthma_n'] for e in effect_subset),'total_control_n':sum(e['control_n'] for e in effect_subset),'pooled_hedges_g':pooled,'se':se,'ci95':[pooled-1.96*se,pooled+1.96*se],'p':float(2*stats.norm.sf(abs(z))),'Q':Q,'Q_df':df,'tau2':tau2,'I2_percent':max(0.0,(Q-df)/Q*100) if Q>0 else 0.0}
res['random_effects_meta_two_cohorts']=meta_analyse(effects[:2])
res['random_effects_meta_all_three_unadjusted']=meta_analyse(effects)
s=pd.read_csv(T/'GSE63142_sample_values.csv')
a=s[s.disease!='normal'].copy();a['severe']=(a.disease=='severe asthma').astype(int)
r,p=stats.spearmanr(a.severe,a.NOS2)
res['GSE63142_within_asthma_severity']={'n_asthma':len(a),'n_severe':int(a.severe.sum()),'n_mildmoderate':int((1-a.severe).sum()),'spearman_severe_vs_mildmoderate':float(r),'p':float(p)}
d=pd.read_csv(T/'GSE4302_target_tests.csv')
keys={}
for gene in ['NOS2','TSC22D3','FKBP5','PER1']:
 for comp in ['paired_change_fluticasone','paired_change_placebo','difference_in_paired_change_fluticasone_minus_placebo','ANCOVA_after_treatment_baseline_adjusted','after_fluticasone_vs_placebo_unpaired']:
  rr=d[(d.gene==gene)&(d.comparison==comp)&(d.primary==True)]
  if len(rr):
   r=rr.iloc[0];keys[f'{gene}|{comp}']={k:(float(r[k]) if pd.notna(r.get(k,np.nan)) else None) for k in ['diff','p','q_within_comparison','wilcoxon_p','ci_low','ci_high'] if k in r.index}
res['GSE4302_treatment']=keys
g=pd.read_csv(T/'GSE4302_fluticasone_DiD_allprobes.csv')
ann=pd.read_csv(T/'affy_u133plus2_annotation.csv',dtype={'entrez':str})
gg=g.merge(ann[['probe','entrez']],on='probe',how='left')
r=gg[gg.entrez=='4843'].iloc[0]
res['GSE4302_global_NOS2_treatment']={'DiD':float(r.DiD),'p':float(r.p),'q':float(r.q),'rank_p':int(r.rank_p),'probes_tested':len(g)}
s4302=pd.read_csv(T/'GSE4302_sample_values.csv')
s4302['batch']=np.select([s4302['sample'].str.contains('GOBMUC',case=False),s4302['sample'].str.contains('SAGEA',case=False),s4302['sample'].str.contains('SMOKEH',case=False),s4302['sample'].str.contains('EXPLANTH',case=False)],['GOBMUC','SAGEA','SMOKEH','EXPLANTH'],default='other')
a=s4302[(s4302.group=='asthma_baseline')&(s4302.batch=='GOBMUC')].NOS2
b=s4302[(s4302.group=='healthy')&(s4302.batch=='GOBMUC')].NOS2
t,p=stats.ttest_ind(a,b,equal_var=False)
res['GSE4302_GOBMUC_same_series_disease']={'asthma_n':len(a),'control_n':len(b),'asthma_mean':float(a.mean()),'control_mean':float(b.mean()),'diff':float(a.mean()-b.mean()),'p':float(p)}
s63142=pd.read_csv(T/'GSE63142_sample_values.csv')
s63142['GSK']=s63142.sample_description.str.contains('GSK',case=False,na=False)
a=s63142[(s63142.disease!='normal')&~s63142.GSK].NOS2
b=s63142[(s63142.disease=='normal')&~s63142.GSK].NOS2
t,p=stats.ttest_ind(a,b,equal_var=False)
res['GSE63142_nonGSK_asthma_vs_normal']={'asthma_n':len(a),'control_n':len(b),'diff':float(a.mean()-b.mean()),'p':float(p)}
json.dump(res,open(T/'key_results.json','w'),indent=2)
print(json.dumps(res,indent=2))
