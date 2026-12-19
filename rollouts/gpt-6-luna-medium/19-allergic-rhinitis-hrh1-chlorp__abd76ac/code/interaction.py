import pandas as pd,numpy as np,glob
meta=pd.read_csv('/app/analysis/metadata.tsv',sep='\t')
d=pd.concat([pd.read_csv(f,sep='\t').set_index(['GeneType','GeneSymbol','ENSG']) for f in sorted(glob.glob('/app/data/raw/*raw_gene*'))],axis=1)
d=d.droplevel([0,2]).groupby(level=0).sum()
lc=np.log2(d.div(d.sum(axis=0),axis=1)*1e6+0.5)
meta['subject']=meta.subject_visit.str.split(';').str[0]
rng=np.random.default_rng(42)
for gene in ['HRH1','HRH2','HDC','PECAM1','EPCAM']:
 vals={}
 for group,m in meta.groupby('disease'):
  ds=[]
  for sub,z in m.groupby('subject'):
   c=z.loc[z.treatment.str.contains('Saline'),'sample'].iloc[0]
   t=z.loc[z.treatment.str.contains('Birch'),'sample'].iloc[0]
   ds.append(lc.loc[gene,t]-lc.loc[gene,c])
  vals[group]=np.array(ds)
 a=vals['disease state: Allergic'];b=vals['disease state: Non-allergic']
 obs=a.mean()-b.mean()
 pool=np.r_[a,b]
 perm=np.array([rng.permutation(pool) for _ in range(20000)])
 null=perm[:,:len(a)].mean(axis=1)-perm[:,len(a):].mean(axis=1)
 p=(1+(np.abs(null)>=abs(obs)).sum())/(len(null)+1)
 boot=rng.choice(a,(20000,len(a))).mean(1)-rng.choice(b,(20000,len(b))).mean(1)
 print(gene,'difference of changes',round(obs,3),'permutation p',round(p,4),'bootstrap CI',np.round(np.quantile(boot,[.025,.975]),3))
