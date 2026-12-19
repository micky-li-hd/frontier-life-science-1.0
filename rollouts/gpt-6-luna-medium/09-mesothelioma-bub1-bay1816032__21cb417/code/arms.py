import pandas as pd,numpy as np,json,os
from scipy.stats import spearmanr,rankdata
bands=pd.read_csv('/app/data/raw/hg19_cytoband.gz',sep='\t',header=None,names=['chr','start','end','band','stain'])
arms=[]
for c,g in bands.groupby('chr'):
 if c not in {f'chr{i}' for i in range(1,23)}:continue
 for arm in ['p','q']:
  h=g[g.band.str.startswith(arm)&g.stain.ne('acen')]
  if len(h):arms.append((c[3:],arm,int(h.start.min()),int(h.end.max())))
print('arms',len(arms))
x=pd.read_csv('/app/analysis/tables/tcga.csv',index_col=0)
for sid in x.index:
 p='/app/data/segments/'+sid+'.json'
 if not os.path.exists(p):continue
 seg=json.load(open(p));vals=[]
 for c,arm,lo,hi in arms:
  s=[(max(0,min(hi,q['end'])-max(lo,q['start'])),q['segmentMean']) for q in seg if str(q['chromosome'])==c and q.get('segmentMean') is not None]
  s=sorted((v,m) for v,m in s if v>0)
  if sum(v for v,m in s)<.5*(hi-lo):continue
  s=sorted(s,key=lambda z:z[1]);w=np.cumsum([v for v,m in s]);vals.append(s[np.searchsorted(w,w[-1]/2)][1])
 if vals:
  x.loc[sid,'arms_covered']=len(vals)
  for t in [.1,.2,.3]:x.loc[sid,'armfrac'+str(t)]=np.mean(np.abs(vals)>t)
x.to_csv('/app/analysis/tables/tcga_arms.csv')
for t in [.1,.2,.3]:
 z=x[['BUB1','MKI67','armfrac'+str(t)]].dropna()
 a,b,c=[rankdata(z[k]) for k in z.columns]
 X=np.column_stack([np.ones(len(c)),b]);a=a-X@np.linalg.lstsq(X,a,rcond=None)[0];c=c-X@np.linalg.lstsq(X,c,rcond=None)[0]
 print('threshold',t,'n',len(z),'median arm fraction',z.iloc[:,2].median(),'rho',spearmanr(z.iloc[:,0],z.iloc[:,2]).statistic,'partial MKI67',np.corrcoef(a,c)[0,1])
print('coverage',x.arms_covered.describe().to_dict())
