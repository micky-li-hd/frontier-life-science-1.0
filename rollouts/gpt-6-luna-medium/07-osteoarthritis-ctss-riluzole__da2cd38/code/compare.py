import pandas as pd,numpy as np,zlib,io
from scipy import stats
a=pd.read_csv('oa.gz',sep='\t',index_col=0)
b=pd.read_csv('normal.gz',sep='\t',index_col=0)
ac=[c for c in a if c not in ['Average OA','Max']]
bc=[c for c in b if c not in ['Average Normal','Max']]
print('normal cols',list(b.columns),'n',len(bc))
for g in ['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN','CTSB','CTSL','PTPRC','CD68']:
 if g not in a.index or g not in b.index:continue
 x=a.loc[g,ac].astype(float);y=b.loc[g,bc].astype(float)
 print(g,'OA mean',round(x.mean(),3),'normal',round(y.mean(),3),'difference',round(x.mean()-y.mean(),3),'MW p',round(stats.mannwhitneyu(x,y).pvalue,5),'OA subsets',round(x.iloc[:10].mean(),3),round(x.iloc[10:].mean(),3),'normal subsets',round(y.iloc[:8].mean(),3),round(y.iloc[8:].mean(),3))
print('normal shape',b.shape)
raw=zlib.decompressobj(31).decompress(open('umi.gz','rb').read())
ls=raw.split(b'\n');print('sc complete rows',len(ls)-2,'header fields',len(ls[0].split(b'\t')),'last',ls[-1][:20])
meta=pd.read_excel('cells.xlsx');print('meta',meta.shape,'cluster counts',meta.Cluster.value_counts(dropna=False).to_dict())
