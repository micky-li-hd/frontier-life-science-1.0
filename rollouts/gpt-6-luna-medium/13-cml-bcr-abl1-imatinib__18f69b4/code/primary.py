import pandas as pd,numpy as np,io
from pathlib import Path
p=Path('/app/analysis/primary')
d={i:pd.read_csv(p/(str(i)+'.csv.gz')).set_index('ID_REF') for i in range(1174271,1174283)}
# GPL table annotation
with open('/app/data/raw/GPL10558.soft') as f:
 for i,l in enumerate(f):
  if l.startswith('!platform_table_begin'):break
ann=pd.read_csv('/app/data/raw/GPL10558.soft',sep='\t',skiprows=i+1,dtype=str,low_memory=False)
ann=ann[['ID','Symbol']].dropna().drop_duplicates('ID').set_index('ID')
ids=d[1174271].index
keep=np.logical_and.reduce([d[i]['Detection Pval'].reindex(ids).to_numpy()<0.05 for i in [1174271,1174272,1174273]])
keep &= ids.isin(ann.index)
ids=ids[keep]
print('baseline detected annotated probes',len(ids))
def diff(a,b):
 return pd.DataFrame({str(j+3):np.log2(d[b+j]['VALUE'].reindex(ids).clip(lower=20)/d[a+j]['VALUE'].reindex(ids).clip(lower=20)) for j in range(3)})
norm=diff(1174271,1174274);hyp=diff(1174277,1174280);oxygen=diff(1174271,1174277)
for name,x in [('drug normoxia',norm),('drug hypoxia',hyp),('hypoxia vehicle',oxygen)]:
 x=x.join(ann)
 g=x.groupby('Symbol')[['3','4','5']].median()
 print(name,'genes',len(g),'median abs gene mean',round(g.mean(axis=1).abs().median(),3))
 print(g.reindex(['ABL1','BCR','CISH','SOCS2','PIM1','MYC','STAT5A']).round(3).to_string())
 g.to_csv('/app/analysis/tables/primary_'+name.replace(' ','_')+'.csv')
