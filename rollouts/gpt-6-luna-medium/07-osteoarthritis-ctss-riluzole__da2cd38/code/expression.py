import pandas as pd,numpy as np
from scipy.stats import spearmanr
d=pd.read_csv('oa.gz',sep='\t',index_col=0)
cols=[c for c in d if c not in ['Average OA','Max']]
print('shape',d.shape,'duplicate genes',d.index.duplicated().sum(),'samples',cols)
genes=['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN','COL1A1','COL3A1','IL1B','CTSB','CTSL','SOX9','PTPRC','LST1','CD68']
print(d.loc[d.index.intersection(genes),cols].agg(['mean','min','max'],axis=1).round(3).to_string())
for subset in [cols,[c for c in cols if c.startswith('OA_Cart')],[c for c in cols if c.startswith('OA_0') or c=='OA_10']]:
 print('subset',len(subset))
 for g in genes[1:]:
  if g in d.index:
   r,p=spearmanr(d.loc['CTSS',subset].astype(float),d.loc[g,subset].astype(float))
   print(g,round(r,3),round(p,5))
