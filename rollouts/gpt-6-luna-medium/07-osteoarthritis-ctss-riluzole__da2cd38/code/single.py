import pandas as pd,numpy as np,re
from scipy import stats
meta=pd.read_excel('cells.xlsx').set_index('Cell')
targets=['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN','COL1A1','COL3A1','SOX9','PTPRC','CD68','CTSB','CTSL','IL1B']
vals={}; total=None
for chunk in pd.read_csv('umi.gz',sep='\t',index_col=0,chunksize=300,dtype={0:str}):
 if total is None:total=np.zeros(chunk.shape[1],dtype=np.float64);cols=chunk.columns.str.strip()
 total+=chunk.sum(axis=0).to_numpy()
 for g in set(targets)&set(chunk.index):vals[g]=chunk.loc[g].to_numpy()
print('genes found',list(vals),'cells',len(cols))
m=meta.reindex(cols); print('matched',m.Cluster.notna().sum(),'total UMI range',total.min(),total.max())
z=pd.DataFrame(vals,index=cols);z['total']=total;z['cluster']=m.Cluster.to_numpy();z['donor']=[c.split('_')[0] for c in cols]
z=z.dropna(subset=['cluster'])
summ=z.groupby('cluster').agg(n=('CTSS','size'),detect=('CTSS',lambda x:(x>0).mean()),ctss=('CTSS','sum'),total=('total','sum'))
summ['CPM']=1e6*summ.ctss/summ.total
print(summ.round(3).to_string())
pb=z.groupby(['donor','cluster'])[list(vals)+['total']].sum()
n=z.groupby(['donor','cluster']).size()
pb=pb[n>=5]
cpm=pb.div(pb.total,axis=0)*1e6
print('donor cluster counts',cpm.groupby('cluster').size().to_dict())
for group in ['HTC','preHTC','ProC','EC','RegC','FC']:
 t=cpm.reset_index().pivot(index='donor',columns='cluster',values='CTSS')
 if group in t and 'HomC' in t:
  pair=t[[group,'HomC']].dropna();diff=np.log2(pair[group]+1)-np.log2(pair.HomC+1)
  print(group,'vs HomC n',len(diff),'mean log2(CPM+1) diff',round(diff.mean(),3),'sign test',stats.binomtest(int((diff>0).sum()),int((diff!=0).sum()),.5).pvalue if (diff!=0).sum() else None)
for g in ['MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN']:
 r,p=stats.spearmanr(np.log1p(cpm.CTSS),np.log1p(cpm[g]));print('pooled donor-cluster',g,len(cpm),round(r,3),round(p,5))
summ.to_csv('cluster_summary.csv');cpm.to_csv('pseudobulk_cpm.csv')
