import gzip,zlib,csv,io
import pandas as pd,numpy as np
from scipy import stats
from pathlib import Path
p=Path('analysis/raw')
s=zlib.decompressobj(31).decompress((p/'GPL8300.annot.gz').read_bytes()).decode(errors='replace')
rows=[l.split('\t') for l in s.splitlines()]
for gene in ['TNIK','ACTA2','COL1A1','COL3A1','FN1','POSTN']:
 print(gene,[(r[0],r[2]) for r in rows if len(r)>3 and r[2]==gene])
meta={}
with gzip.open(p/'GSE1724.gz','rt') as h:
 for l in h:
  if l.startswith('!Sample_title'):
   meta['title']=next(csv.reader([l],delimiter='\t'))[1:]
  if l.startswith('!series_matrix_table_begin'):
   mat=pd.read_csv(h,sep='\t',index_col=0,comment='!');break
print('shape',mat.shape,'range',np.nanmin(mat.values),np.nanmax(mat.values))
for gene in ['TNIK','ACTA2','COL1A1','COL3A1','FN1','POSTN']:
 probes=[r[0] for r in rows if len(r)>3 and r[2]==gene and r[0] in mat.index]
 if not probes: continue
 for probe in probes:
  a=mat.loc[probe].to_numpy(dtype=float)
  print(gene,probe,'values',np.round(a,2))
  if np.min(a)>0 and np.max(a)>50: a=np.log2(a)
  diff=a[1::2]-a[::2]
  print('paired change',np.round(diff,3),'mean',diff.mean(),'paired t p',stats.ttest_1samp(diff,0).pvalue)
  print('IPF paired change',diff[-3:].mean(),'control',diff[:3].mean())
