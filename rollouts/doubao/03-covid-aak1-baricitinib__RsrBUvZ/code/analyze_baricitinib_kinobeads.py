#!/usr/bin/env python3
import json
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

p='/app/data/Baricitinib_supplement_final.csv'
df=pd.read_csv(p,low_memory=False)
df=df[df['Gene Name'].notna()]
df=df[df['Gene Name']!='Gene Name'].copy()
print('rows',len(df),'columns',len(df.columns))
print('lysates',df['Lysate'].value_counts(dropna=False).to_dict())
print('beads',df['Beads'].value_counts(dropna=False).to_dict())
print('classifications',df['Target Classification'].value_counts(dropna=False).to_dict())
for col in ['EC50','Apparent Kd','R2','Correction Factor','Slope','Bottom','Top']:
    df[col]=pd.to_numeric(df[col],errors='coerce')

dose_cols=['Relative Intensity DMSO','Relative Intensity 3 nM','Relative Intensity 10 nM',
           'Relative Intensity 30 nM','Relative Intensity 100 nM','Relative Intensity 300 nM',
           'Relative Intensity 1000 nM','Relative Intensity 3000 nM','Relative Intensity 30000 nM']
doses=np.array([0,3,10,30,100,300,1000,3000,30000],dtype=float)
for c in dose_cols: df[c]=pd.to_numeric(df[c],errors='coerce')

rows=[]
for _,r in df.iterrows():
    if r['Gene Name'] not in ['AAK1','BMP2K','GAK','JAK1','JAK2','JAK3','TYK2','AP2A1','AP2A2','AP2B1']:
        continue
    y=r[dose_cols].to_numpy(dtype=float)
    mask=np.isfinite(y)
    # Fit all finite points. DMSO is fixed at x=1 nM-equivalent only for numerical fitting? No:
    # fit positive doses with a 4PL and separately report DMSO. This avoids arbitrary x=0 substitution.
    # Include DMSO (dose 0): the 4PL limit at x=0 is the top plateau.
    m=mask
    x=doses[m]; yy=y[m]
    def pred(par):
        bottom,top,logec50,slope=par
        ec50=np.exp(logec50)
        return bottom+(top-bottom)/(1+(x/ec50)**slope)
    if m.sum()>=4 and np.nanmax(yy)-np.nanmin(yy)>0.1:
        top0=max(1.0,float(yy[0]))
        bottom0=max(0.0,float(np.nanmin(yy[-2:])))
        init=[bottom0,top0,np.log(max(30,float(r['EC50']) if np.isfinite(r['EC50']) and r['EC50']>0 else 100)),1.0]
        lo=[-1.0,0.2,np.log(0.1),0.05]
        hi=[1.2,2.0,np.log(1e7),10.0]
        init=np.minimum(np.maximum(init,np.array(lo)+1e-6),np.array(hi)-1e-6)
        fit=least_squares(lambda par: pred(par)-yy,init,bounds=(lo,hi),max_nfev=20000)
        bottom,top,logec50,slope=fit.x
        ec50=np.exp(logec50)
        resid=yy-pred(fit.x)
        ss_res=np.sum(resid**2)
        ss_tot=np.sum((yy-yy.mean())**2)
        r2=1-ss_res/ss_tot if ss_tot>0 else np.nan
    else:
        bottom=top=ec50=slope=r2=np.nan
    rec={'gene':r['Gene Name'],'lysate':r['Lysate'],'beads':r['Beads'],
         'classification':r['Target Classification'],'reported_ec50_nM':r['EC50'],
         'reported_apparent_kd_nM':r['Apparent Kd'],'reported_r2':r['R2'],
         'refit_ec50_nM':ec50,'refit_slope':slope,'refit_bottom':bottom,'refit_top':top,'refit_r2':r2,
         'dmso':y[0] if len(y) else np.nan,'y3':y[1],'y10':y[2],'y30':y[3],'y100':y[4],
         'y300':y[5],'y1000':y[6],'y3000':y[7],'y30000':y[8]}
    rows.append(rec)
    print('\n',json.dumps(rec,indent=2))
out=pd.DataFrame(rows)
out.to_csv('/app/analysis/screen_results/baricitinib_kinobeads_selected.tsv',sep='\t',index=False)

# Rank high-confidence AAK1 within each assay section by reported apparent Kd (values parsed from raw pipeline).
hc=df[df['Target Classification'].astype(str).str.lower().eq('high confidence') & np.isfinite(df['Apparent Kd'])].copy()
hc['rank_kd']=hc.groupby(['Lysate','Beads'])['Apparent Kd'].rank(method='min')
print('\nHigh confidence rows',len(hc),'sections',hc.groupby(['Lysate','Beads']).ngroups)
for _,r in hc[hc['Gene Name']=='AAK1'].iterrows():
    sec=hc[(hc.Lysate==r.Lysate)&(hc.Beads==r.Beads)]
    print('AAK1 section',r.Lysate,r.Beads,'Kd',r['Apparent Kd'],'rank',int(r.rank_kd),'of',len(sec))
    print(sec.sort_values('Apparent Kd')[['Gene Name','Apparent Kd','EC50','R2']].head(30).to_string(index=False))
hc.to_csv('/app/analysis/screen_results/baricitinib_kinobeads_high_confidence.tsv',sep='\t',index=False)
