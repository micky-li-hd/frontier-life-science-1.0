import glob,os,gzip,re
import numpy as np,pandas as pd,h5py
from scipy import sparse,stats
from itertools import product
from scipy.linalg import null_space
root='/app/data/raw/'
soft=gzip.open(root+'family.soft.gz','rt').read()
meta={}
for s in soft.split('^SAMPLE = ')[1:]:
 acc=s.splitlines()[0]; d=dict(x.split(': ',1) for x in re.findall(r'!Sample_characteristics_ch1 = (.*)',s) if ': ' in x)
 meta[acc]=dict(stage=int(d['late stage'].split()[-1]),age=float(d.get('age','nan')),sex=d['Sex'],block=d['slide block'])
genes=['IFITM3','OAS3','STAT3','B2M','C3','CCL4','TBK1','TRAF3']
out=[]
for f in sorted(glob.glob(root+'*h5')):
 acc=os.path.basename(f).split('_')[0]
 cf=glob.glob(root+acc+'*csv.gz')[0]
 c=pd.read_csv(cf).set_index('cell_id')
 with h5py.File(f) as h:
  m=h['matrix']; names=np.array([x.decode() for x in m['features/name'][:]])
  types=np.array([x.decode() for x in m['features/feature_type'][:]])
  bar=[x.decode() for x in m['barcodes'][:]]
  mat=sparse.csc_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:]))
 c=c.loc[bar]
 qc=c.qc_pass.fillna(False).to_numpy(dtype=bool)
 for ct in ['All','Micro/Macro/T','Astro','ExcN']:
  mask=qc & (np.ones(len(c),bool) if ct=='All' else (c.celltype.to_numpy()==ct)&c.celltype_depth_ok_nCount_ge6.fillna(False).to_numpy(dtype=bool))
  counts=np.asarray(mat[:,mask].sum(axis=1)).ravel()
  rec=dict(acc=acc,celltype=ct,ncells=int(mask.sum()),library=int(counts[types=='Gene Expression'].sum()),**meta[acc])
  for g in genes:rec[g]=int(counts[np.where(names==g)[0][0]])
  out.append(rec)
d=pd.DataFrame(out);d.to_csv('/app/analysis/tables/pseudobulk.csv',index=False)
print('samples',d.acc.nunique(),'missing age',d[d.celltype=='All'].age.isna().sum())
print(pd.crosstab(d[d.celltype=='All'].block,d[d.celltype=='All'].stage))
print(d.groupby('celltype').ncells.agg(['min','max']))
rng=np.random.default_rng(1802);results=[]
for ct in ['All','Micro/Macro/T','Astro','ExcN']:
 v=d[d.celltype==ct].dropna(subset=['age']).sort_values('acc').reset_index(drop=True)
 # stage 2/3 versus 0; age missing excluded
 z=(v.stage>0).astype(float).to_numpy()
 nuisance=pd.concat([pd.Series(1.,index=v.index,name='intercept'),(v.age-v.age.mean()).rename('age'),pd.get_dummies(v[['sex','block']],drop_first=True,dtype=float)],axis=1).to_numpy(float)
 X=np.column_stack([nuisance,z]); pin=np.linalg.pinv(X); H=X@pin
 df=len(z)-np.linalg.matrix_rank(X)
 R=np.eye(len(z))-nuisance@np.linalg.pinv(nuisance)
 # Freedman-Lane residual permutations within slide block
 groups=[np.array(ix) for ix in v.groupby('block').indices.values()]
 perms=np.tile(np.arange(len(z)),(4999,1))
 for row in perms:
  for ix in groups:row[ix]=rng.permutation(ix)
 for g in genes:
  y=np.log2((v[g].to_numpy()+0.5)/(v.library.to_numpy()+1)*1e6)
  beta=(pin@y)[-1];res=y-H@y
  se=np.sqrt((res@res/df)*(pin[-1]@pin[-1]))
  t=beta/se if se>0 else 0
  e=R@y; yp=e[perms] # nuisance fitted values need not be added for coefficient or residual
  b=yp@pin[-1]; rp=yp-yp@H.T
  sep=np.sqrt((rp**2).sum(axis=1)/df*(pin[-1]@pin[-1]))
  tp=np.divide(b,sep,out=np.zeros_like(b),where=sep>0)
  p=(1+(abs(tp)>=abs(t)).sum())/(len(tp)+1)
  results.append(dict(celltype=ct,gene=g,n=len(z),beta=beta,ci_low=beta-stats.t.ppf(.975,df)*se,ci_high=beta+stats.t.ppf(.975,df)*se,p_perm=p))
r=pd.DataFrame(results);r.to_csv('/app/analysis/tables/brain_results.csv',index=False)
print(r.round(4).to_string(index=False))
