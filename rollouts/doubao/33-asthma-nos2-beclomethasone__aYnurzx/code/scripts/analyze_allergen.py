#!/usr/bin/env python3
import csv,zipfile,re
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
ROOT=Path('/app');RAW=ROOT/'data/raw/geo';OUT=ROOT/'analysis/tables'
GENES={'NOS1':'4842','NOS2':'4843','NOS3':'4846','POSTN':'10631','SERPINB2':'5055','CCL26':'10344','MUC5AC':'4586','FOXJ1':'2302'}
rows=[];header=None
for line in open(RAW/'A-AFFY-1.adf.txt',errors='replace'):
 if line.startswith('Composite Element Name\t'):
  header=line.rstrip('\n').split('\t');break
idx={x:i for i,x in enumerate(header)}
for line in open(RAW/'A-AFFY-1.adf.txt',errors='replace'):
 f=line.rstrip('\n').split('\t')
 if len(f)<2:continue
 def get(name):
  i=idx.get(name,-1);return f[i] if 0<=i<len(f) else ''
 rows.append((f[0],get('Composite Element Database Entry[locus]'),get('Composite Element Database Entry[refseq]')))
ann=pd.DataFrame(rows,columns=['probe','entrez','refseq']).drop_duplicates('probe')
z=zipfile.ZipFile(RAW/'E-GEOD-3004.processed.1.zip');name=z.namelist()[0]
df=pd.read_csv(z.open(name),sep='\t',skiprows=[1])
df=df.rename(columns={df.columns[0]:'probe'}).set_index('probe')
df=df.apply(pd.to_numeric,errors='coerce')
print('matrix',df.shape,'columns',df.columns.tolist())
print('raw medians',df.median().round(1).to_dict())
log=np.log2(df.clip(lower=0)+1)
meta={}
for c in df.columns:
 m=re.match(r'(Subject \d+) (Pre|Post) allergen challenge',c)
 if m:meta[c]={'subject':m.group(1),'condition':m.group(2).lower()}
 else:print('UNMATCHED',c)
meta=pd.DataFrame(meta).T
print(meta)
norm=log.sub(log.median(axis=0),axis=1)
res=[]
for gene,entrez in GENES.items():
 probes=ann.loc[ann.entrez==entrez,'probe'];probes=[p for p in probes if p in log.index]
 for p in probes:
  for flavor,mat in [('log2',log),('median_centered_log2',norm)]:
   pre=[];post=[]
   for subj in sorted(meta.subject.unique()):
    c0=meta.index[(meta.subject==subj)&(meta.condition=='pre')][0];c1=meta.index[(meta.subject==subj)&(meta.condition=='post')][0]
    pre.append(mat.loc[p,c0]);post.append(mat.loc[p,c1])
   pre=np.array(pre);post=np.array(post);delta=post-pre
   t,pv=stats.ttest_rel(post,pre)
   try:w=stats.wilcoxon(post,pre,alternative='two-sided',method='exact');wp=w.pvalue
   except Exception as e:wp=np.nan
   res.append({'gene':gene,'entrez':entrez,'probe':p,'method':flavor,'n_pairs':len(delta),'mean_pre':pre.mean(),'mean_post':post.mean(),'mean_post_minus_pre':delta.mean(),'median_paired_change':np.median(delta),'paired_t_p':pv,'wilcoxon_p':wp,**{f'{s}_change':d for s,d in zip(sorted(meta.subject.unique()),delta)}})
res=pd.DataFrame(res);res.to_csv(OUT/'GSE3004_allergen_paired_tests.csv',index=False)
print(res[res.method=='log2'][['gene','probe','n_pairs','mean_pre','mean_post','mean_post_minus_pre','paired_t_p','wilcoxon_p']].to_string(index=False))
pairs=[]
for subj in sorted(meta.subject.unique()):
 c0=meta.index[(meta.subject==subj)&(meta.condition=='pre')][0];c1=meta.index[(meta.subject==subj)&(meta.condition=='post')][0];pairs.append((c0,c1))
pre=log[[x[0] for x in pairs]].to_numpy();post=log[[x[1] for x in pairs]].to_numpy();delta=post-pre
md=delta.mean(1);sd=delta.std(1,ddof=1);t=md/(sd/np.sqrt(len(pairs)))
pv=2*stats.t.sf(np.abs(t),df=len(pairs)-1)
q=multipletests(np.nan_to_num(pv,nan=1),method='fdr_bh')[1]
g=pd.DataFrame({'probe':log.index,'mean_change':md,'t':t,'p':pv,'q':q}).sort_values('p').reset_index(drop=True);g['rank_p']=np.arange(1,len(g)+1)
g.to_csv(OUT/'GSE3004_allergen_allprobes.csv',index=False)
print('global NOS2')
print(g.merge(ann[['probe','entrez']],on='probe').query("entrez=='4843'")[['probe','mean_change','p','q','rank_p']].to_string(index=False))
