import pandas as pd,numpy as np,glob,itertools
from scipy import stats
meta=pd.read_csv('/app/analysis/metadata.tsv',sep='\t')
frames=[pd.read_csv(f,sep='\t') for f in sorted(glob.glob('/app/data/raw/*raw_gene*'))]
d=pd.concat([x.set_index(['GeneType','GeneSymbol','ENSG']) for x in frames],axis=1)
counts=d.droplevel([0,2]); counts=counts.groupby(level=0).sum()
lib=counts.sum(axis=0)
lc=np.log2(counts.div(lib,axis=1)*1e6+0.5)
print('shape',counts.shape,'library range',lib.min(),lib.max(),'metadata matched',set(meta['sample'])==set(lc.columns))
meta['subject']=meta.subject_visit.str.split(';').str[0]
genes=['HRH1','HRH2','HRH3','HRH4','HDC','TPSAB1','TPSB2','KIT','PECAM1','VWF','KDR','CLDN5','TUBB3','SCN9A','TRPV1','CALCA','EPCAM']
out=[]
for gene in genes:
 if gene not in lc.index: continue
 for disease,m in meta.groupby('disease'):
  dif=[]; base=[]; post=[]
  for subject,z in m.groupby('subject'):
   if len(z)!=2: continue
   c=z.loc[z.treatment.str.contains('Saline'),'sample'].iloc[0]
   t=z.loc[z.treatment.str.contains('Birch'),'sample'].iloc[0]
   base.append(lc.loc[gene,c]);post.append(lc.loc[gene,t]);dif.append(lc.loc[gene,t]-lc.loc[gene,c])
  v=np.array(dif); n=len(v)
  signs=np.array(list(itertools.product([-1,1],repeat=n)))
  p=np.mean(np.abs((signs*v).mean(axis=1))>=abs(v.mean())-1e-12)
  print(gene,disease.split(':')[-1].strip(),n,'base %.2f post %.2f delta %.2f p %.4f'%(np.mean(base),np.mean(post),v.mean(),p))
  out.append([gene,disease,n,np.mean(base),np.mean(post),v.mean(),p])
pd.DataFrame(out,columns=['gene','group','n','baseline_log2cpm','post_log2cpm','delta','signflip_p']).to_csv('/app/analysis/tables/challenge.csv',index=False)
