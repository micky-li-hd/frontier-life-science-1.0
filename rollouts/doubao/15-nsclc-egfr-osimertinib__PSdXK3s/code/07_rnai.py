#!/usr/bin/env python3
import csv,json
from pathlib import Path
import pandas as pd,numpy as np
from scipy import stats
ROOT=Path('/app');OUT=ROOT/'analysis/rnai';OUT.mkdir(exist_ok=True)
p=ROOT/'data/demeter2/D2_combined_gene_dep_scores.csv'
with open(p,newline='') as f:
 r=csv.reader(f);header=next(r)
 egfr=None
 for row in r:
  if row[0].startswith('EGFR ('):
   egfr=row;break
if egfr is None:raise RuntimeError('EGFR not found')
scores=pd.DataFrame({'CCLE_ID':header[1:],'EGFR_RNAi_dependency':pd.to_numeric(egfr[1:],errors='coerce')})
ann=pd.read_csv(ROOT/'analysis/integrated/all_models_egfr_annotations.csv',low_memory=False)
lookup={}
for row in ann.itertuples():
 for value in [row.CCLEName,row.StrippedCellLineName,row.CellLineName]:
  if isinstance(value,str):lookup.setdefault(value.upper(),row.ModelID)
scores['ModelID']=scores.CCLE_ID.str.upper().map(lookup)
# CCLE names replace punctuation; use a second alphanumeric-only key.
def alnum(s):return ''.join(c for c in str(s).upper() if c.isalnum())
lookup2={}
for row in ann.itertuples():
 for value in [row.CCLEName,row.StrippedCellLineName,row.CellLineName]:
  if isinstance(value,str):lookup2.setdefault(alnum(value),row.ModelID)
scores['ModelID']=scores.ModelID.fillna(scores.CCLE_ID.map(lookup2))
scores=scores.merge(ann[['ModelID','CellLineName','OncotreeSubtype','OncotreePrimaryDisease','genotype',
                         'egfr_changes','has_T790M']],on='ModelID',how='left')
scores.to_csv(OUT/'rnai_egfr_dependency.csv',index=False)

def compare(x,y):
 x=np.asarray(x,float);y=np.asarray(y,float);x=x[np.isfinite(x)];y=y[np.isfinite(y)]
 out={'n_mutant':len(x),'n_WT':len(y),'mutant_median':float(np.median(x)) if len(x) else None,
      'WT_median':float(np.median(y)) if len(y) else None,'mutant_mean':float(np.mean(x)) if len(x) else None,
      'WT_mean':float(np.mean(y)) if len(y) else None}
 if len(x)>=2 and len(y)>=2:
  t=stats.ttest_ind(x,y,equal_var=False);u=stats.mannwhitneyu(x,y,alternative='two-sided')
  out.update({'welch_p':float(t.pvalue),'welch_t':float(t.statistic),'mannwhitney_p':float(u.pvalue),
              'mean_difference_mutant_minus_WT':float(np.mean(x)-np.mean(y))})
 return out
res={'source':'DEMETER2 combined RNAi gene dependency posterior means, figshare 6025238',
     'n_ccle_columns':len(scores),'n_mapped_models':int(scores.ModelID.nunique()),'comparisons':{}}
for co in ['strict_LUAD','NSCLC_primary']:
 sub=scores[scores.ModelID.isin(set(ann.loc[ann.OncotreeSubtype.eq('Lung Adenocarcinoma') if co=='strict_LUAD' else ann.OncotreePrimaryDisease.eq('Non-Small Cell Lung Cancer'),'ModelID']))]
 wt=sub[sub.genotype=='EGFR_WT']
 res['comparisons'][co]={'genotype_counts_with_scores':sub.groupby('genotype').EGFR_RNAi_dependency.count().to_dict()}
 for mut in ['exon19del','L858R','activating']:
  mg=sub[sub.genotype.isin(['exon19del','L858R'])] if mut=='activating' else sub[sub.genotype==mut]
  res['comparisons'][co][mut]=compare(mg.EGFR_RNAi_dependency,wt.EGFR_RNAi_dependency)
with open(OUT/'rnai_results.json','w') as f:json.dump(res,f,indent=2)
print(json.dumps(res,indent=2))
print(scores[scores.genotype.isin(['exon19del','L858R'])][['CCLE_ID','CellLineName','genotype','EGFR_RNAi_dependency','egfr_changes']].sort_values(['genotype','EGFR_RNAi_dependency']).to_string(index=False))
