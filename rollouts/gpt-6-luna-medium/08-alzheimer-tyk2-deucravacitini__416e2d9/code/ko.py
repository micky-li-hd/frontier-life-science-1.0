import pandas as pd,numpy as np,gzip,re,glob
from scipy import stats
ids={'Ifit1':'ENSMUSG00000034459','Isg15':'ENSMUSG00000035692','Mx1':'ENSMUSG00000000386','Oas1a':'ENSMUSG00000052776','Stat1':'ENSMUSG00000026104','Irf7':'ENSMUSG00000025498','Ifit3':'ENSMUSG00000074896','Cxcl10':'ENSMUSG00000034855','Tyk2':'ENSMUSG00000032175'}
results=[]
for g in ['GSE146102','GSE146103']:
 t=gzip.open('/app/data/raw/'+g+'.soft.gz','rt').read()
 meta={}
 for s in t.split('^SAMPLE = ')[1:]:
  title=re.search(r'!Sample_title = (.*)',s).group(1)
  m=re.match(r'(CRO416A\d+):\s*(.*?)\s*rep\d+',title)
  if not m:raise ValueError(title)
  name,condition=m.groups()
  condition=' '.join(condition.lower().split())
  genotype='KO' if 'ko' in condition else 'WT'
  stim='mock' if 'mock' in condition else ('III' if 'ifnl' in condition else 'I')
  dose='mock' if stim=='mock' else re.search(r'(\d+(?:\.\d+)?)\s*ng/ml',condition).group(1)
  meta[name]=(genotype,stim,dose)
 f=glob.glob('/app/data/raw/'+g+'*counts*')[0]
 d=pd.read_csv(f,sep='\t',index_col=0)
 assert set(d.columns)==set(meta),(set(d.columns)-set(meta),set(meta)-set(d.columns))
 print(g,'groups',pd.Series(list(meta.values())).value_counts().to_dict())
 for gene,ens in ids.items():assert ens in d.index,(gene,ens)
 vals=np.log2(d.loc[list(ids.values())]+1)
 vals.index=list(ids.keys())
 vals.loc['IFN_score']=vals.loc[['Ifit1','Isg15','Oas1a','Stat1','Irf7','Ifit3','Cxcl10']].mean(axis=0)
 for gene in vals.index:
  for stim,dose in sorted({(s,do) for ge,s,do in meta.values() if s!='mock'}):
   groups=[]
   for ge,st,do in [('WT',stim,dose),('WT','mock','mock'),('KO',stim,dose),('KO','mock','mock')]:
    cols=[k for k,v in meta.items() if v==(ge,st,do)]
    groups.append(vals.loc[gene,cols].to_numpy())
   if any(len(x)<2 for x in groups):continue
   means=[x.mean() for x in groups]
   delta=(means[0]-means[1])-(means[2]-means[3])
   vs=np.array([x.var(ddof=1)/len(x) for x in groups])
   se=np.sqrt(vs.sum());df=vs.sum()**2/sum(v**2/(len(x)-1) for v,x in zip(vs,groups))
   ci=stats.t.ppf(.975,df)*se
   p=2*stats.t.sf(abs(delta/se),df) if se else 1
   results.append(dict(series=g,gene=gene,stim=stim,dose=dose,wt_induction=means[0]-means[1],ko_induction=means[2]-means[3],interaction=delta,ci_low=delta-ci,ci_high=delta+ci,p=p))
r=pd.DataFrame(results);r.to_csv('/app/analysis/tables/ko_results.csv',index=False)
print(r[r.gene=='IFN_score'].round(4).to_string(index=False))
