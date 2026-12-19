#!/usr/bin/env python3
import csv,json,zipfile
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats

ROOT=Path('/app')
ZIP=ROOT/'data/sanger/Project_Score2_fitness_scores.zip'
NAME='Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_fold_change_values_20250624.tsv'
OUT=ROOT/'analysis/sanger';OUT.mkdir(parents=True,exist_ok=True)
with zipfile.ZipFile(ZIP) as z, z.open(NAME) as raw:
    import io
    f=io.TextIOWrapper(raw,encoding='utf-8')
    reader=csv.reader(f,delimiter='\t')
    names=next(reader); ids=next(reader); sources=next(reader); qc=next(reader)
    records=[]
    for j in range(3,len(ids)):
        records.append({'column_index':j,'model_name':names[j],'SIDM':ids[j],
                        'source':sources[j],'qc_pass':qc[j]})
    egfr_row=None
    for row in reader:
        if len(row)>1 and row[1]=='EGFR':
            egfr_row=row;break
if egfr_row is None:raise RuntimeError('EGFR row not found')
for rec in records:
    j=rec['column_index']
    value=egfr_row[j] if j<len(egfr_row) else ''
    rec['EGFR_fitness_fold_change']=float(value) if value not in {'','NA','NaN'} else np.nan
score=pd.DataFrame(records)
models=pd.read_csv(ROOT/'data/sanger/model_list_latest.csv.gz',low_memory=False)
score=score.merge(models[['model_id','BROAD_ID','CCLE_ID','cancer_type_detail','tissue']],
                  left_on='SIDM',right_on='model_id',how='left')
score.to_csv(OUT/'sanger_egfr_fitness_all_columns.csv',index=False)

ann=pd.read_csv(ROOT/'analysis/integrated/all_models_egfr_annotations.csv',low_memory=False)
merged=score.merge(ann[['ModelID','CellLineName','OncotreeSubtype','OncotreePrimaryDisease','genotype',
                        'egfr_changes','has_T790M','CRISPRGeneEffect','CRISPRGeneEffectUncorrected',
                        'EGFR_log2_TPM_plus1']],left_on='BROAD_ID',right_on='ModelID',how='left')
merged.to_csv(OUT/'sanger_egfr_fitness_merged.csv',index=False)

# Primary independent replication uses Sanger-generated, QC-passing screens.
def compare(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float);x=x[np.isfinite(x)];y=y[np.isfinite(y)]
    out={'n_mutant':len(x),'n_WT':len(y),'mutant_median':float(np.median(x)) if len(x) else None,
         'WT_median':float(np.median(y)) if len(y) else None,
         'mutant_mean':float(np.mean(x)) if len(x) else None,
         'WT_mean':float(np.mean(y)) if len(y) else None}
    if len(x)>=2 and len(y)>=2:
        t=stats.ttest_ind(x,y,equal_var=False);u=stats.mannwhitneyu(x,y,alternative='two-sided')
        out.update({'welch_p':float(t.pvalue),'welch_t':float(t.statistic),
                    'mannwhitney_p':float(u.pvalue),'mannwhitney_U':float(u.statistic),
                    'mean_difference_mutant_minus_WT':float(np.mean(x)-np.mean(y))})
    return out
results={'source':'Sanger Project Score2 combined fitness fold-change matrix; EGFR row extracted from raw TSV',
         'n_columns':len(score),'source_counts':score.source.value_counts().to_dict(),
         'qc_counts':score.qc_pass.value_counts().to_dict(),'comparisons':{}}
for source in ['Sanger','Broad']:
    for cohort in ['strict_LUAD','NSCLC_primary']:
        if cohort=='strict_LUAD':
            subset=merged[(merged.OncotreeSubtype=='Lung Adenocarcinoma')]
        else:
            subset=merged[merged.OncotreePrimaryDisease=='Non-Small Cell Lung Cancer']
        subset=subset[(subset.source==source)&(subset.qc_pass.astype(str).str.upper()=='TRUE')]
        wt=subset[subset.genotype=='EGFR_WT']
        for mut in ['exon19del','L858R','activating']:
            mg=subset[subset.genotype.isin(['exon19del','L858R'])] if mut=='activating' else subset[subset.genotype==mut]
            results['comparisons'][f'{source}_{cohort}_{mut}']=compare(mg.EGFR_fitness_fold_change,wt.EGFR_fitness_fold_change)
with open(OUT/'sanger_results.json','w') as f:json.dump(results,f,indent=2)
print(json.dumps({k:v for k,v in results.items() if k!='comparisons'},indent=2))
for k,v in results['comparisons'].items():print(k,json.dumps(v))
print('\nEGFR mutant rows')
print(merged[merged.genotype.isin(['exon19del','L858R'])][['source','qc_pass','SIDM','model_name','BROAD_ID','CellLineName',
      'genotype','EGFR_fitness_fold_change','CRISPRGeneEffect','egfr_changes']].sort_values(['source','genotype']).to_string(index=False))
