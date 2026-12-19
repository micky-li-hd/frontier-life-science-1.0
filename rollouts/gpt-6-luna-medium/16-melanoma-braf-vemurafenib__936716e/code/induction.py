import sqlite3,glob,gzip,io,itertools
import numpy as np,pandas as pd
from scipy import stats
db=sqlite3.connect(glob.glob('/app/analysis/annotation/hgu133plus2.db/**/*.sqlite',recursive=True)[0])
genes={'BRAF':673,'DUSP6':1848,'SPRY2':10253,'ETV4':2118,'ETV5':2119,'FOS':2353,'CCND1':595,'CDKN1A':1026,'CDKN2A':1029,'MKI67':4288,'GAPDH':2597}
with gzip.open('/app/data/raw/GSE46801_series_matrix.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!Sample_data_processing'): print(l[:250])
  if l.startswith('!series_matrix_table_begin'):break
 d=pd.read_csv(io.StringIO(''.join(l for l in f if not l.startswith('!'))),sep='\t',index_col=0)
for gene,gid in genes.items():
 probes=[r[0] for r in db.execute('select probe_id from probes where gene_id=? and is_multiple=0',(str(gid),)) if r[0] in d.index]
 if not probes:continue
 x=d.loc[probes].median(axis=0).values
 un,vec,mut=x[:3],x[3:6],x[6:9]
 obs=mut.mean()-vec.mean()
 perm=[]
 for ix in itertools.combinations(range(6),3):
  z=np.r_[vec,mut];other=list(set(range(6))-set(ix))
  perm.append(z[list(ix)].mean()-z[other].mean())
 p=np.mean(np.abs(perm)>=abs(obs)-1e-10)
 print(gene,'probes',len(probes),'means uninfected/vector/BRAF',np.round([un.mean(),vec.mean(),mut.mean()],3),'delta',round(obs,3),'exact p',round(p,3))
