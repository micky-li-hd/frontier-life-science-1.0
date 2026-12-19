import gzip,io,zlib,itertools
import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
raw='/app/data/raw/'
import sqlite3,glob
db=sqlite3.connect(glob.glob('/app/analysis/annotation/hugene10sttranscriptcluster.db/**/*.sqlite',recursive=True)[0])
ids={'DUSP6':1848,'SPRY2':10253,'ETV4':2118,'FOS':2353,'GAPDH':2597,'RPLP0':6175,'JUN':3725,'CCND1':595}
mapping={}
for gene,gid in ids.items():
 for probe, in db.execute('select probe_id from probes where gene_id=? and is_multiple=0',(str(gid),)):
  mapping[probe]=gene
print('mapped probes',mapping)
def read(acc):
 with gzip.open(raw+acc+'_series_matrix.txt.gz','rt') as f:
  for l in f:
   if l.startswith('!Sample_title'): titles=[x.strip('"') for x in l.rstrip().split('\t')[1:]]
   if l.startswith('!series_matrix_table_begin'):break
  lines=[]
  for l in f:
   if l.startswith('!'):break
   lines.append(l)
 d=pd.read_csv(io.StringIO(''.join(lines)),sep='\t',index_col=0)
 d.index=d.index.astype(str)
 return d,titles
for acc in ['GSE42872','GSE50649']:
 d,t=read(acc);print('\n',acc,d.shape,t)
 if acc=='GSE42872':
  a=d.iloc[:,:3].to_numpy();b=d.iloc[:,3:].to_numpy()
  delta=b.mean(1)-a.mean(1)
  p=stats.ttest_ind(b,a,axis=1,equal_var=False,nan_policy='omit').pvalue
  q=multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]
  perms=[]
  for ix in itertools.combinations(range(6),3):
   other=list(set(range(6))-set(ix))
   perms.append(d.iloc[:,list(ix)].mean(1).values-d.iloc[:,other].mean(1).values)
  perm=np.mean(np.abs(perms)>=np.abs(delta)[None,:]-1e-10,axis=0)
  res=pd.DataFrame({'gene':d.index.map(mapping),'delta':delta,'welch_p':p,'BH_all_probes':q,'exact_label_p':perm},index=d.index)
  print(res.dropna(subset=['gene']).to_string())
  res.to_csv('/app/analysis/tables/GSE42872_stats.csv')
 else:
  for i,g in mapping.items():
   if i not in d.index:continue
   x=d.loc[i].values
   print(g,'shMITF drug delta',round(x[2:4].mean()-x[:2].mean(),3),'shSCR drug delta',round(x[6:8].mean()-x[4:6].mean(),3),'MITF KD vehicle delta',round(x[:2].mean()-x[4:6].mean(),3))
