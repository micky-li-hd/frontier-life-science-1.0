import openpyxl,pandas as pd,numpy as np,re
from scipy import stats
base='/app/analysis/raw/PXD071902_'
files={'WT':'wt-ppr_final_TTR.xlsx','V30M':'v30m-ppr_TTR.xlsx','V122I':'v122i-ppr_TTR.xlsx'}
times=[30,150,900,5400,14400]
records=[]
for variant,fn in files.items():
 ws=openpyxl.load_workbook(base+fn,read_only=True,data_only=True).active
 rows=list(ws.iter_rows(min_row=3,values_only=True))
 for row in rows:
  state=row[0]
  if not state: continue
  start,end=int(row[1]),int(row[2]); seq=row[3]; charge=row[5]
  for ti,t in enumerate(times):
   for rep in range(2):
    c=7+ti*6+rep*6
    if c+5>=len(row): continue
    pct=row[c+3]; conf=row[c+5]
    if isinstance(pct,(int,float)) and conf!='Low':
     records.append((variant,state,start,end,seq,charge,t,rep,pct,conf))
d=pd.DataFrame(records,columns=['variant','state','start','end','sequence','charge','time','rep','pctD','conf'])
print('records',len(d)); print(d.groupby(['variant','state']).size())
print('states',d.groupby(['variant','state']).time.nunique())
# average charge and technical replicate measurements per peptide/state/time
p=d.groupby(['variant','state','start','end','sequence','time'],as_index=False).pctD.median()
for state in d.state.unique():
 print('\nSTATE',state,'peptides',p[p.state==state].groupby(['start','end']).ngroups)
# Compare explicit WT and V30M unbound states by start/end/time
wt=p[(p.variant=='WT')&(p.state=='TTR_WT')]
vm=p[(p.variant=='V30M')&(p.state=='TTR_V30M')]
m=wt.merge(vm,on=['start','end','time'],suffixes=('_wt','_vm'))
m['delta']=m.pctD_vm-m.pctD_wt
print('\nmatched rows',len(m),'peptides',m.groupby(['start','end']).ngroups)
print(m.groupby('time').agg(n=('delta','size'),median_delta=('delta','median'),mean_delta=('delta','mean'),frac_pos=('delta',lambda x:(x>0).mean()),wilcoxon_p=('delta',lambda x:stats.wilcoxon(x).pvalue if len(x)>0 else np.nan)).to_string())
# peptide-level early mean delta
early=m[m.time.isin([30,150])].groupby(['start','end','sequence_wt'],as_index=False).agg(delta=('delta','mean'),mid=('start',lambda x:0))
early['mid']=(early.start+early.end)/2
print('\nTop early increased peptides')
print(early.sort_values('delta',ascending=False).head(25).to_string(index=False))
print('\nTop decreased')
print(early.sort_values('delta').head(15).to_string(index=False))
# WT tolcapone effects
wt_tol=p[(p.variant=='WT')&(p.state=='TTR_WT_Tol')]
mt=wt.merge(wt_tol,on=['start','end','time'],suffixes=('_unbound','_tol'))
mt['delta']=mt.pctD_tol-mt.pctD_unbound
print('\nWT tolcapone vs unbound')
print(mt.groupby('time').agg(n=('delta','size'),median_delta=('delta','median'),mean_delta=('delta','mean'),frac_neg=('delta',lambda x:(x<0).mean()),wilcoxon_p=('delta',lambda x:stats.wilcoxon(x).pvalue)).to_string())
earlyt=mt[mt.time.isin([30,150])].groupby(['start','end'],as_index=False).agg(delta=('delta','mean'))
print(earlyt.sort_values('delta').head(20).to_string(index=False))

# Persist compact tables and a summary; overlapping peptides are not independent.
import json
outdir='/app/analysis/processed'
wt_time_rows=[]
for t,g in m.groupby('time'):
 wt_time_rows.append({
  'time_s':int(t),'n_matched_peptides':int(len(g)),
  'median_delta_percent_D':float(g.delta.median()),
  'mean_delta_percent_D':float(g.delta.mean()),
  'fraction_positive':float((g.delta>0).mean()),
  'wilcoxon_p_overlapping_peptides':float(stats.wilcoxon(g.delta).pvalue),
 })
wt_time=pd.DataFrame(wt_time_rows)
wt_time.to_csv(outdir+'/hdx_V30M_minus_WT_by_time.tsv',sep='\t',index=False)
m['mid']=(m.start+m.end)/2
m['bin_start']=((m.mid-1)//10*10+1).astype(int)
bin_df=m.groupby(['time','bin_start'],as_index=False).delta.mean()
bin_df.to_csv(outdir+'/hdx_V30M_minus_WT_10residue_bins.tsv',sep='\t',index=False)
bin_rows=[]
for t,g in bin_df.groupby('time'):
 bin_rows.append({'time_s':int(t),'n_bins':int(len(g)),'median_bin_delta':float(g.delta.median()),
                  'n_positive_bins':int((g.delta>0).sum()),
                  'wilcoxon_p_bins':float(stats.wilcoxon(g.delta).pvalue)})
bin_time=pd.DataFrame(bin_rows)
bin_time.to_csv(outdir+'/hdx_V30M_minus_WT_bin_tests.tsv',sep='\t',index=False)
tol_rows=[]
for t,g in mt.groupby('time'):
 tol_rows.append({'time_s':int(t),'n_matched_peptides':int(len(g)),
                  'median_delta_percent_D':float(g.delta.median()),
                  'wilcoxon_p_overlapping_peptides':float(stats.wilcoxon(g.delta).pvalue)})
tol_time=pd.DataFrame(tol_rows)
tol_time.to_csv(outdir+'/hdx_WT_tolcapone_minus_unbound_by_time.tsv',sep='\t',index=False)
summary={
 'source':'PXD071902 HDX peptide-level workbooks',
 'percent_D_filter':'Conf != Low; median across charge states and two replicate blocks per peptide/state/time',
 'V30M_vs_WT':wt_time_rows,
 'ten_residue_bin_tests':bin_rows,
 'WT_tolcapone_control_not_tafamidis':tol_rows,
 'interpretation':'Peptide-level tests are nominal because peptides overlap. Bin-level tests do not establish a coherent global destabilization. Neither analysis measures tetramer dissociation.',
}
with open(outdir+'/hdx_summary.json','w') as f: json.dump(summary,f,indent=2)
print('\nSAVED SUMMARY')
print(json.dumps(summary,indent=2))
