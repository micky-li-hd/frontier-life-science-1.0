#!/usr/bin/env python3
import json,re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROOT=Path('/app');OUT=ROOT/'analysis/pride';OUT.mkdir(parents=True,exist_ok=True)
files={'four_cell_mix':ROOT/'data/pride/Osimertinib_supplement_final.csv',
       'BT474':ROOT/'data/pride/Osimertinib_inBT474_supplement_final.csv'}
dose_cols={}
for c in pd.read_csv(files['BT474'],nrows=0).columns:
    match=re.fullmatch(r'Relative Intensity (\d+) nM',c)
    if match:dose_cols[int(match.group(1))]=c
doses=np.array(sorted(dose_cols),dtype=float)

def curve(x,top,bottom,ec50,hill):
    return bottom+(top-bottom)/(1+(x/ec50)**hill)

def fit_row(y):
    y=np.asarray(y,float)
    valid=np.isfinite(y)
    x=doses[valid];y=y[valid]
    if len(x)<6:return {}
    bottom0=float(np.quantile(y[-3:],0.5));top0=max(0.8,float(np.median(y[:2])))
    initial=[top0,min(0.5,bottom0),500.0,1.0]
    lower=[0.3,-0.5,1.0,0.2];upper=[2.0,0.8,100000.0,6.0]
    try:
        result=least_squares(lambda p:curve(x,*p)-y,initial,bounds=(lower,upper),
                             loss='soft_l1',f_scale=0.25,max_nfev=5000)
        top,bottom,ec50,hill=result.x
        pred=curve(x,*result.x)
        ss_res=float(np.sum((y-pred)**2));ss_tot=float(np.sum((y-y.mean())**2))
        return {'top':float(top),'bottom':float(bottom),'half_depletion_nM':float(ec50),
                'hill':float(hill),'R2':float(1-ss_res/ss_tot) if ss_tot>0 else None,
                'rmse':float(np.sqrt(ss_res/len(y))),'n_doses':len(x),
                'intensity_100nM':float(y[np.where(x==100)[0][0]]) if 100 in x else None,
                'intensity_300nM':float(y[np.where(x==300)[0][0]]) if 300 in x else None,
                'intensity_1000nM':float(y[np.where(x==1000)[0][0]]) if 1000 in x else None}
    except Exception:
        return {}

all_fits=[];key={}
for label,path in files.items():
    data=pd.read_csv(path)
    records=[]
    for row in data.itertuples(index=False):
        y=[getattr(row,'_'+str(list(data.columns).index(dose_cols[d])+1)) if False else None for d in doses]
        # Use positional series to avoid sanitized itertuples column names.
    for idx,row in data.iterrows():
        fit=fit_row([row[dose_cols[d]] for d in doses])
        record={'dataset':label,'Gene Name':row['Gene Name'],'Lysate':row.Lysate,**fit}
        records.append(record)
        if row['Gene Name'] in {'EGFR','ERBB2','ERBB3','ERBB4','SRC','BTK','MET','ALK'}:
            key[f'{label}_{row["Gene Name"]}']={
                'raw_relative_intensity_by_dose_nM':{str(int(d)):float(row[dose_cols[d]]) for d in doses},
                'raw_DMSO':float(row['Relative Intensity DMSO']),**fit}
    fits=pd.DataFrame(records)
    fits.to_csv(OUT/f'{label}_all_curve_fits.csv',index=False)
    all_fits.append(fits)
    good=fits[(fits.R2>=0.8)&(fits.bottom<0.5)&(fits['top']>0.7)&(fits.half_depletion_nM<30000)]
    egfr=fits[fits['Gene Name']=='EGFR'].iloc[0]
    key[label+'_EGFR_rank_among_qualified_curves_by_lower_EC50']=int((good.half_depletion_nM<egfr.half_depletion_nM).sum())+1
    key[label+'_qualified_curve_count']=int(len(good))
combined=pd.concat(all_fits,ignore_index=True)
combined.to_csv(OUT/'all_curve_fits.csv',index=False)
with open(OUT/'pride_binding_results.json','w') as handle:json.dump(key,handle,indent=2)
print(json.dumps(key,indent=2))
