import gzip,csv,itertools
import numpy as np,pandas as pd
from scipy import stats
def readgeo(path):
 meta={}; rows=[]; table=False
 with gzip.open(path,'rt',errors='replace') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'): table=True; continue
   if l.startswith('!series_matrix_table_end'): break
   if table: rows.append(next(csv.reader([l],delimiter='\t')))
   elif l.startswith('!Sample_'):
    a=next(csv.reader([l],delimiter='\t')); meta.setdefault(a[0],[]).append(a[1:])
 return meta,pd.DataFrame(rows[1:],columns=rows[0]).set_index('ID_REF').astype(float)
