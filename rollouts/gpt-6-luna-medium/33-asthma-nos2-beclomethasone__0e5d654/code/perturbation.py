import tarfile,gzip,io,csv,requests
import numpy as np,pandas as pd
from scipy import stats
from itertools import product
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198683/matrix/GSE198683_series_matrix.txt.gz'
r=requests.get(u);r.raise_for_status()
s=gzip.decompress(r.content).decode()
titles=next(next(csv.reader([l],delimiter='\t'))[1:] for l in s.splitlines() if l.startswith('!Sample_title'))
gsm=next(next(csv.reader([l],delimiter='\t'))[1:] for l in s.splitlines() if l.startswith('!Sample_geo_accession'))
arr=[];names=[]
with tarfile.open('analysis/GSE198683.tar') as t:
 for g in gsm:
  m=next(m for m in t.getmembers() if m.name.startswith(g+'_'))
  df=pd.read_csv(io.BytesIO(gzip.decompress(t.extractfile(m).read())),sep='\t',header=None,names=['id','symbol','count']).set_index(['id','symbol'])
  arr.append(df['count'])
c=pd.concat(arr,axis=1);c.columns=titles
assert not c.isna().any().any()
v=c.values
keep=(v>0).all(axis=1)
gm=np.exp(np.log(v[keep]).mean(axis=1))
sf=np.median(v[keep]/gm[:,None],axis=0)
norm=v/sf
print('shape',v.shape,'size factors',np.round(sf,3))
for gene in ['NOS2','NOS1','NOS3','FKBP5','TSC22D3','IL6']:
 ix=np.where(c.index.get_level_values('symbol')==gene)[0]
 if len(ix)!=1:print(gene,'rows',len(ix));continue
 y=np.log2(norm[ix[0]]+0.5).reshape(4,4)
 print(gene,'raw',v[ix[0]].reshape(4,4).tolist())
 for label,d in [('dex-control',y[:,3]-y[:,0]),('dex+IL17 minus IL17',y[:,2]-y[:,1])]:
  p=np.mean([abs(np.mean(d*np.array(z)))>=abs(d.mean())-1e-12 for z in product([-1,1],repeat=4)])
  ci=stats.t.interval(.95,3,loc=d.mean(),scale=stats.sem(d))
  print(label,'paired log2 differences',np.round(d,3),'mean',round(d.mean(),3),'t CI',np.round(ci,3),'exact signflip p',p)
