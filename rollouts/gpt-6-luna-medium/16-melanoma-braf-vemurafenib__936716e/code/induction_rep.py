import sqlite3,glob,gzip,io,itertools
import numpy as np,pandas as pd
db=sqlite3.connect(glob.glob('/app/analysis/annotation/hgu133plus2.db/**/*.sqlite',recursive=True)[0])
with gzip.open('/app/data/raw/GSE13827_series_matrix.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!series_matrix_table_begin'):break
 d=pd.read_csv(io.StringIO(''.join(l for l in f if not l.startswith('!'))),sep='\t',index_col=0)
print('shape',d.shape,'quantiles',np.quantile(d.values,[0,.01,.5,.99,1]))
genes={'DUSP6':1848,'SPRY2':10253,'ETV4':2118,'ETV5':2119,'FOS':2353,'CCND1':595,'CDKN1A':1026,'MKI67':4288,'GAPDH':2597}
for gene,gid in genes.items():
 probes=[r[0] for r in db.execute('select probe_id from probes where gene_id=? and is_multiple=0',(str(gid),)) if r[0] in d.index]
 x=np.log2(d.loc[probes].clip(lower=1)).median(axis=0).values
 print(gene,'probes',len(probes),'BRAF/control',np.round([x[:2].mean(),x[2:].mean()],3),'delta',round(x[:2].mean()-x[2:].mean(),3))
