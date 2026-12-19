#!/usr/bin/env python3
import csv,zipfile,re
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
ROOT=Path('/app');RAW=ROOT/'data/raw/geo';OUT=ROOT/'analysis/tables'
GENES={'NOS1':'4842','NOS2':'4843','NOS3':'4846','POSTN':'10631','SERPINB2':'5055','CCL26':'10344','FOXJ1':'2302','PTPRC':'5788','EPCAM':'4072','TSC22D3':'1831','FKBP5':'2289','PER1':'5187','DUSP1':'1843','ZBTB16':'7704'}
import importlib.util
spec=importlib.util.spec_from_file_location('a41861',ROOT/'analysis/scripts/analyze_41861.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
ann=m.annotation();ann.to_csv(OUT/'affy_u133plus2_annotation.csv',index=False)
rows=list(csv.DictReader(open(RAW/'E-GEOD-4302.sdrf.txt'),delimiter='\t'))
meta={}
for r in rows:
 desc=r['Description'];scan=r['Hybridization Name']
 if 'Healthy control' in desc:group='healthy'
 elif 'Asthmatic at baseline' in desc:group='asthma_baseline'
 elif 'Asthmatic after Placebo' in desc:group='after_placebo'
 elif 'Asthmatic after Flovent' in desc:group='after_fluticasone'
 elif 'Smoker' in desc:group='smoker'
 else:group='other'
 mm=re.match(r'^(\d+).*SageA2?$',scan,re.I)
 subject=mm.group(1) if mm else None
 phase='after' if re.search(r'SageA2$',scan,re.I) else ('baseline' if subject else None)
 meta[scan]={'gsm':r['Source Name'].replace('GSE4302',''),'description':desc,'group':group,'subject':subject,'phase':phase}
z=zipfile.ZipFile(RAW/'E-GEOD-4302.processed.1.zip');df=pd.read_csv(z.open(z.namelist()[0]),sep='\t',skiprows=[1]).rename(columns=lambda x:x.strip())
df=df.rename(columns={df.columns[0]:'probe'}).set_index('probe').apply(pd.to_numeric,errors='coerce')
print('matrix',df.shape,'metadata',len(meta),'unmatched columns',[c for c in df.columns if c not in meta])
meta=pd.DataFrame([meta[c] for c in df.columns],index=df.columns)
print(meta.groupby('group').size().to_dict())
pairs=[]
for subj in sorted(meta.subject.dropna().unique()):
 b=meta.index[(meta.subject==subj)&(meta.phase=='baseline')].tolist();a=meta.index[(meta.subject==subj)&(meta.phase=='after')].tolist()
 if len(b)==1 and len(a)==1:
  trt=meta.loc[a[0],'group'];pairs.append({'subject':subj,'baseline':b[0],'after':a[0],'group':trt})
print('complete inferred pairs',len(pairs),pd.DataFrame(pairs).groupby('group').size().to_dict())
pd.DataFrame(pairs).to_csv(OUT/'GSE4302_inferred_pairs.csv',index=False)

def get_probes(gene):
 return [p for p in ann.loc[ann.entrez==GENES[gene],'probe'] if p in df.index]
def choose(gene,cols):
 ps=get_probes(gene)
 if not ps:return None
 return df.loc[ps,cols].mean(axis=1).idxmax()
def welch(x,y):
 x=np.asarray(x,float);y=np.asarray(y,float);nx=len(x);ny=len(y)
 t,p=stats.ttest_ind(x,y,equal_var=False)
 sp=np.sqrt(((nx-1)*x.var(ddof=1)+(ny-1)*y.var(ddof=1))/(nx+ny-2));d=(x.mean()-y.mean())/sp if sp>0 else np.nan;g=d*(1-3/(4*(nx+ny)-9))
 return {'n1':nx,'n0':ny,'mean1':x.mean(),'mean0':y.mean(),'diff':x.mean()-y.mean(),'hedges_g':g,'p':p,'mannwhitney_p':stats.mannwhitneyu(x,y).pvalue}
base=meta.index[meta.group=='asthma_baseline'];healthy=meta.index[meta.group=='healthy']
fl=[p for p in pairs if p['group']=='after_fluticasone'];pl=[p for p in pairs if p['group']=='after_placebo']
results=[];sample_rows=[]
for gene in GENES:
 ps=get_probes(gene)
 if not ps: print('missing',gene);continue
 primary=choose(gene,list(base)+list(healthy))
 for probe in ps:
  rec0={'gene':gene,'probe':probe,'primary':probe==primary}
  s=welch(df.loc[probe,base],df.loc[probe,healthy]);results.append({**rec0,'comparison':'baseline_asthma_vs_healthy',**s})
  fa=[p['after'] for p in fl];pa=[p['after'] for p in pl]
  s=welch(df.loc[probe,fa],df.loc[probe,pa]);results.append({**rec0,'comparison':'after_fluticasone_vs_placebo_unpaired',**s})
  fd=np.array([df.loc[probe,p['after']]-df.loc[probe,p['baseline']] for p in fl]);pdlt=np.array([df.loc[probe,p['after']]-df.loc[probe,p['baseline']] for p in pl])
  for label,delta in [('fluticasone',fd),('placebo',pdlt)]:
   t,pv=stats.ttest_1samp(delta,0)
   results.append({**rec0,'comparison':f'paired_change_{label}','n1':len(delta),'mean1':delta.mean(),'diff':delta.mean(),'p':pv,'wilcoxon_p':stats.wilcoxon(delta).pvalue})
  s=welch(fd,pdlt)
  results.append({**rec0,'comparison':'difference_in_paired_change_fluticasone_minus_placebo',**s})
  if probe==primary:
   rr=[]
   for p in pairs:
    rr.append({'after':df.loc[probe,p['after']],'baseline':df.loc[probe,p['baseline']],'trt':int(p['group']=='after_fluticasone')})
   dd=pd.DataFrame(rr)
   fit=smf.ols('after ~ trt + baseline',data=dd).fit(cov_type='HC3')
   results.append({**rec0,'comparison':'ANCOVA_after_treatment_baseline_adjusted','diff':fit.params['trt'],'p':fit.pvalues['trt'],'ci_low':fit.conf_int().loc['trt',0],'ci_high':fit.conf_int().loc['trt',1],'n1':len(dd)})
for c in df.columns:
 rec={'sample':c,**meta.loc[c].to_dict()}
 for gene in GENES:
  p=choose(gene,list(df.columns))
  if p is not None:rec[gene]=df.loc[p,c]
 sample_rows.append(rec)
res=pd.DataFrame(results)
res['q_within_comparison']=np.nan
for comp,idx in res.groupby('comparison').groups.items():
 res.loc[idx,'q_within_comparison']=multipletests(res.loc[idx,'p'].fillna(1),method='fdr_bh')[1]
res.to_csv(OUT/'GSE4302_target_tests.csv',index=False)
pd.DataFrame(sample_rows).to_csv(OUT/'GSE4302_sample_values.csv',index=False)
show=res[res.primary & res.gene.isin(['NOS1','NOS2','NOS3','TSC22D3','FKBP5','PER1','DUSP1'])]
print(show[['gene','comparison','probe','n1','n0','diff','hedges_g','p','q_within_comparison','wilcoxon_p','ci_low','ci_high']].to_string(index=False))
print('\nNOS2 probe sensitivity')
print(res[(res.gene=='NOS2')&res.comparison.isin(['baseline_asthma_vs_healthy','difference_in_paired_change_fluticasone_minus_placebo'])][['probe','primary','comparison','diff','p']].to_string(index=False))
def welch_matrix(A,B):
 na=A.shape[1];nb=B.shape[1];ma=A.mean(1);mb=B.mean(1);va=A.var(1,ddof=1);vb=B.var(1,ddof=1)
 se=np.sqrt(va/na+vb/nb);t=(ma-mb)/se;dfree=(va/na+vb/nb)**2/((va/na)**2/(na-1)+(vb/nb)**2/(nb-1));p=2*stats.t.sf(np.abs(t),dfree)
 q=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
 return ma-mb,p,q
for name,A,B in [('baseline_asthma_vs_healthy',df[base].to_numpy(),df[healthy].to_numpy())]:
 diff,p,q=welch_matrix(A,B);g=pd.DataFrame({'probe':df.index,'diff':diff,'p':p,'q':q}).sort_values('p').reset_index(drop=True);g['rank_p']=np.arange(1,len(g)+1);g.to_csv(OUT/'GSE4302_disease_allprobes.csv',index=False)
 print('global disease NOS2',g.merge(ann[['probe','entrez']],on='probe').query("entrez=='4843'")[['probe','diff','p','q','rank_p']].to_dict('records'))
subjects=[p['subject'] for p in pairs];before=np.column_stack([df[p['baseline']].to_numpy() for p in pairs]);after=np.column_stack([df[p['after']].to_numpy() for p in pairs]);delta=after-before
trt=np.array([p['group']=='after_fluticasone' for p in pairs]);diff,p,q=welch_matrix(delta[:,trt],delta[:,~trt]);g=pd.DataFrame({'probe':df.index,'DiD':diff,'p':p,'q':q}).sort_values('p').reset_index(drop=True);g['rank_p']=np.arange(1,len(g)+1);g.to_csv(OUT/'GSE4302_fluticasone_DiD_allprobes.csv',index=False)
print('global treatment NOS2',g.merge(ann[['probe','entrez']],on='probe').query("entrez=='4843'")[['probe','DiD','p','q','rank_p']].to_dict('records'))
