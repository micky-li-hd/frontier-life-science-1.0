#!/usr/bin/env python3
import json,zipfile,io,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT=Path('/app');OUT=ROOT/'analysis/gdsc';OUT.mkdir(parents=True,exist_ok=True)
ZIP=ROOT/'data/sanger/GDSC2_public_raw_data_27Oct23.zip'
NAME='GDSC2_public_raw_data_27Oct23/GDSC2_public_raw_data_27Oct23.csv'
COLS=['SCAN_ID','BARCODE','CELL_LINE_NAME','SANGER_MODEL_ID','DRUGSET_ID','ASSAY','DURATION',
      'POSITION','TAG','DRUG_ID','CONC','INTENSITY']
drug_parts=[];control_parts=[];total=0;start=time.time()
with zipfile.ZipFile(ZIP) as z, z.open(NAME) as raw:
    for chunk in pd.read_csv(raw,usecols=COLS,chunksize=500000,low_memory=False):
        total += len(chunk)
        drug_id=pd.to_numeric(chunk.DRUG_ID,errors='coerce')
        drug_parts.append(chunk.loc[drug_id.eq(1919)].copy())
        control_parts.append(chunk.loc[chunk.TAG.isin(['NC-1','NC-0','B'])].copy())
        if total % 5000000 < 500000:
            print('rows',total,'elapsed',round(time.time()-start,1),flush=True)
drug=pd.concat(drug_parts,ignore_index=True)
controls=pd.concat(control_parts,ignore_index=True)
scans=set(drug.SCAN_ID)
controls=controls[controls.SCAN_ID.isin(scans)]
drug.to_csv(OUT/'osimertinib_raw_wells.csv',index=False)
controls.to_csv(OUT/'osimertinib_plate_controls.csv',index=False)
print('total rows',total,'drug rows',len(drug),'drug scans',drug.SCAN_ID.nunique(),
      'control rows',len(controls),'elapsed',time.time()-start)

# One value per scan/tag/position; duplicate tag rows at a position are not
# independent measurements, so average duplicated labels before plate medians.
controls['INTENSITY']=pd.to_numeric(controls.INTENSITY,errors='coerce')
controls=controls[np.isfinite(controls.INTENSITY)]
plate={}
for scan,frame in controls.groupby('SCAN_ID'):
    dmso=frame[frame.TAG=='NC-1'].groupby('POSITION').INTENSITY.mean()
    if len(dmso)<2:
        dmso=frame[frame.TAG=='NC-0'].groupby('POSITION').INTENSITY.mean()
    blank=frame[frame.TAG=='B'].groupby('POSITION').INTENSITY.mean()
    plate[scan]={'dmso_median':float(dmso.median()),'dmso_n':int(len(dmso)),
                 'blank_median':float(blank.median()) if len(blank) else 0.0,
                 'blank_n':int(len(blank))}
plate_df=pd.DataFrame.from_dict(plate,orient='index').rename_axis('SCAN_ID').reset_index()
drug['CONC']=pd.to_numeric(drug.CONC,errors='coerce')
drug['INTENSITY']=pd.to_numeric(drug.INTENSITY,errors='coerce')
drug=drug[np.isfinite(drug.CONC)&np.isfinite(drug.INTENSITY)&(drug.CONC>0)]
drug=drug.merge(plate_df,on='SCAN_ID',how='left')
drug['viability']=(drug.INTENSITY-drug.blank_median)/(drug.dmso_median-drug.blank_median)
drug.to_csv(OUT/'osimertinib_normalized_wells.csv',index=False)

ann=pd.read_csv(ROOT/'analysis/integrated/all_models_egfr_annotations.csv',low_memory=False)
# Map first by Sanger SIDM when available, then by stripped cell-line name via
# the Sanger model table's BROAD_ID.
sm=pd.read_csv(ROOT/'data/sanger/model_list_latest.csv.gz',low_memory=False)
sid_to_broad=sm.set_index('model_id').BROAD_ID.to_dict()
drug['ModelID']=drug.SANGER_MODEL_ID.map(sid_to_broad)
name_to_broad=sm.assign(upper=sm.model_name.str.upper()).dropna(subset=['BROAD_ID']).set_index('upper').BROAD_ID.to_dict()
drug['ModelID']=drug.ModelID.fillna(drug.CELL_LINE_NAME.str.upper().map(name_to_broad))
drug=drug.merge(ann[['ModelID','CellLineName','OncotreeSubtype','OncotreePrimaryDisease','genotype',
                     'egfr_changes','has_T790M','CRISPRGeneEffect','CRISPRGeneEffectUncorrected']],
                on='ModelID',how='left')
drug.to_csv(OUT/'osimertinib_normalized_wells_annotated.csv',index=False)

# Average replicate wells at each cell line/scan/concentration. Summaries are
# computed per master cell line after averaging across independent scans only
# at the concentration level later; scan-level curves remain available.
curve_rows=[]
for (model,scan),frame in drug.groupby(['ModelID','SCAN_ID'],dropna=True):
    dose=frame.groupby('CONC').viability.mean().sort_index()
    if len(dose)<4:continue
    x=np.log10(dose.index.to_numpy());y=dose.to_numpy()
    auc=np.trapezoid(y,x)/(x.max()-x.min())
    curve_rows.append({'ModelID':model,'SCAN_ID':scan,'CellLineName':frame.CELL_LINE_NAME.iloc[0],
                       'genotype':frame.genotype.iloc[0],'egfr_changes':frame.egfr_changes.iloc[0],
                       'n_doses':len(dose),'viability_auc':auc,
                       'viability_at_highest_conc':y[-1],
                       'mean_viability_low_three_doses':y[:min(3,len(y))].mean(),
                       'dmso_n':frame.dmso_n.iloc[0],'blank_n':frame.blank_n.iloc[0]})
curves=pd.DataFrame(curve_rows)
curves.to_csv(OUT/'gdsc_curve_summaries_by_scan.csv',index=False)
# One curve per model: median across scans at each concentration, then AUC.
model_rows=[]
for model,frame in drug.groupby('ModelID',dropna=True):
    dose=frame.groupby('CONC').viability.median().sort_index()
    if len(dose)<4:continue
    x=np.log10(dose.index.to_numpy());y=dose.to_numpy()
    model_rows.append({'ModelID':model,'CellLineName':frame.CELL_LINE_NAME.iloc[0],
                       'genotype':frame.genotype.iloc[0],'egfr_changes':frame.egfr_changes.iloc[0],
                       'n_scans':frame.SCAN_ID.nunique(),'n_doses':len(dose),
                       'viability_auc':np.trapezoid(y,x)/(x.max()-x.min()),
                       'viability_at_highest_conc':y[-1],
                       'mean_viability_low_three_doses':y[:min(3,len(y))].mean()})
models_response=pd.DataFrame(model_rows)
models_response=models_response.merge(ann[['ModelID','CRISPRGeneEffect','CRISPRGeneEffectUncorrected']],on='ModelID',how='left')
models_response.to_csv(OUT/'gdsc_response_by_model.csv',index=False)

def compare(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float);x=x[np.isfinite(x)];y=y[np.isfinite(y)]
    out={'n_mutant':len(x),'n_WT':len(y),'mutant_median':float(np.median(x)) if len(x) else None,
         'WT_median':float(np.median(y)) if len(y) else None,
         'mutant_mean':float(np.mean(x)) if len(x) else None,'WT_mean':float(np.mean(y)) if len(y) else None}
    if len(x)>=2 and len(y)>=2:
        t=stats.ttest_ind(x,y,equal_var=False);u=stats.mannwhitneyu(x,y,alternative='two-sided')
        out.update({'welch_p':float(t.pvalue),'welch_t':float(t.statistic),'mannwhitney_p':float(u.pvalue),
                    'mean_difference_mutant_minus_WT':float(np.mean(x)-np.mean(y))})
    return out
results={'drug_id':1919,'raw_well_rows_scanned':total,'osimertinib_well_rows':len(drug),
         'n_scans':int(drug.SCAN_ID.nunique()),'n_models':int(drug.ModelID.nunique()),
         'normalization':'viability=(INTENSITY-B)/(median NC-1-B); NC-0 fallback if <2 NC-1 wells; no published IC50 used',
         'comparisons':{}}
for cohort in ['strict_LUAD','NSCLC_primary']:
    if cohort=='strict_LUAD':
        ids=set(ann.loc[ann.OncotreeSubtype=='Lung Adenocarcinoma','ModelID'])
    else:
        ids=set(ann.loc[ann.OncotreePrimaryDisease=='Non-Small Cell Lung Cancer','ModelID'])
    sub=models_response[models_response.ModelID.isin(ids)]
    wt=sub[sub.genotype=='EGFR_WT']
    results['comparisons'][cohort]={'genotype_counts':sub.genotype.value_counts().to_dict()}
    for mut in ['exon19del','L858R','activating']:
        mg=sub[sub.genotype.isin(['exon19del','L858R'])] if mut=='activating' else sub[sub.genotype==mut]
        results['comparisons'][cohort][mut]=compare(mg.viability_auc,wt.viability_auc)
with open(OUT/'gdsc_results.json','w') as f:json.dump(results,f,indent=2)
print(json.dumps(results,indent=2))
print('\nMutant response rows')
print(models_response[models_response.genotype.isin(['exon19del','L858R'])].sort_values(['genotype','viability_auc']).to_string(index=False))
