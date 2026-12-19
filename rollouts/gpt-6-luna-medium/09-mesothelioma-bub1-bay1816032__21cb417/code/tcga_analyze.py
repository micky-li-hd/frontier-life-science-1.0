import pandas as pd,numpy as np,json,glob,os
from scipy.stats import spearmanr,rankdata
genes={699:'BUB1',701:'BUB1B',4085:'MAD2L1',7272:'TTK',9212:'AURKB',5347:'PLK1',4288:'MKI67',5111:'PCNA'}
x=None
for g,name in genes.items():
 z=pd.DataFrame(json.load(open(f'/app/data/segments/gene{g}.json'))).set_index('sampleId')['value'].rename(name)
 x=z.to_frame() if x is None else x.join(z)
samples=json.load(open('/app/analysis/samples.json'))
for s in samples:
 p='/app/data/segments/'+s['sampleId']+'.json'
 if not os.path.exists(p):continue
 seg=json.load(open(p))
 seg=[q for q in seg if str(q['chromosome']) in {str(i) for i in range(1,23)} and q['end']>q['start'] and q.get('segmentMean') is not None]
 if not seg:continue
 lens=np.array([q['end']-q['start'] for q in seg]); means=np.array([q['segmentMean'] for q in seg])
 for t in [.1,.2,.3]:
  x.loc[s['sampleId'],'burden'+str(t)]=lens[np.abs(means)>t].sum()/lens.sum()
x.to_csv('/app/analysis/tables/tcga.csv')
print('complete',x.dropna().shape,'burden .2 median',x['burden0.2'].median())
def partial(a,b,c):
 a=rankdata(a);b=rankdata(b);c=rankdata(c)
 X=np.column_stack([np.ones(len(c)),c])
 a=a-X@np.linalg.lstsq(X,a,rcond=None)[0];b=b-X@np.linalg.lstsq(X,b,rcond=None)[0]
 return np.corrcoef(a,b)[0,1]
rng=np.random.default_rng(42)
for name in ['BUB1B','MAD2L1','TTK','AURKB','PLK1','MKI67','PCNA','burden0.1','burden0.2','burden0.3']:
 z=x[list(dict.fromkeys(['BUB1',name,'MKI67']))].dropna()
 r=spearmanr(z.BUB1,z[name]).statistic
 print(name,'n',len(z),'rho',round(r,3),end='')
 if name!='MKI67':
  p=partial(z.BUB1,z[name],z.MKI67)
  ar=z.to_numpy();boots=[]
  for _ in range(1000):
   v=ar[rng.integers(0,len(ar),len(ar))];boots.append(partial(v[:,0],v[:,1],v[:,2]))
  print(' partial MKI67',round(p,3),'bootstrap CI',np.round(np.quantile(boots,[.025,.975]),3))
 else:print()
