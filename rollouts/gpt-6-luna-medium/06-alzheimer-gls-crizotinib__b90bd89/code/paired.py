from geoutil import *
m,a=readgeo('data/raw/GSE1297.gz')
n,b=readgeo('data/raw/GSE28146.gz')
def meta(m,cols):
 d=pd.DataFrame(index=range(len(m['!Sample_title'][0])))
 for arr in m['!Sample_characteristics_ch1']:
  if ': ' in arr[0]:
   k=arr[0].split(': ')[0].lower()
   d[k]=[v.split(': ',1)[-1] for v in arr]
 d['ref']=[v.split()[-1] for v in m['!Sample_title'][0]]
 return d.set_index('ref')
u=meta(m,None);v=meta(n,None)
u.index=a.columns.map(dict(zip(m['!Sample_title'][0],u.index)).get) if False else u.index
print('shared donor IDs',len(u.index.intersection(v.index)))
braak=pd.to_numeric(u.braak)
for p in ['203157_s_at','203158_s_at','203159_at','211414_at','221510_s_at','203540_at']:
 if p not in a.index or p not in b.index: continue
 x=pd.Series(np.log2(a.loc[p].clip(lower=1).values),index=u.index)
 y=pd.Series(np.log2(b.loc[p].clip(lower=1).values),index=v.index)
 common=x.index.intersection(y.index)
 print(p,'fresh rho Braak',stats.spearmanr(x,braak),'FFPE rho Braak',stats.spearmanr(y.loc[common],braak.loc[common]),'paired rho',stats.spearmanr(x.loc[common],y.loc[common]))
