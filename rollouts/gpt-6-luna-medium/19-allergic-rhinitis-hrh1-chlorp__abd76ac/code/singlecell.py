import tarfile,glob,io
import numpy as np,pandas as pd
from scipy.io import mmread
from scipy import sparse
out=[]
for f in sorted(glob.glob('/app/data/raw/*.tar.gz')):
 with tarfile.open(f) as tar:
  files={x.name.split('/')[-1]:x for x in tar if x.isfile()}
  read=lambda n:tar.extractfile(files[n])
  genes=pd.read_csv(read('genes.tsv'),sep='\t',header=None)
  bar=pd.read_csv(read('barcodes.tsv'),sep='\t',header=None)
  mat=mmread(read('matrix.mtx')).tocsr()
 names=genes[1].astype(str).to_numpy()
 total=np.asarray(mat.sum(axis=0)).ravel()
 ng=np.asarray((mat>0).sum(axis=0)).ravel()
 mt=np.asarray(mat[np.char.startswith(names.astype(str),'MT-')].sum(axis=0)).ravel()
 qc=(total>=500)&(ng>=200)&(mt/np.maximum(total,1)<0.2)
 def expr(g):
  idx=np.where(names==g)[0]
  return np.asarray(mat[idx].sum(axis=0)).ravel() if len(idx) else np.zeros(mat.shape[1])
 end=['PECAM1','VWF','KDR','EMCN','CLDN5']
 neu=['TUBB3','OMP','GNG13','ADCY3','UCHL1','SCN9A']
 mast=['TPSAB1','TPSB2','KIT','HDC']
 epi=['EPCAM','KRT18','KRT19']
 cats={}
 for name,markers in [('endothelial',end),('neural_like',neu),('mast_like',mast),('epithelial',epi)]:
  cats[name]=np.sum([expr(g)>0 for g in markers],axis=0)>=2
 cats['all_QC']=np.ones(len(qc),dtype=bool)
 print(f.split('/')[-1],'matrix',mat.shape,'QC',qc.sum())
 for cat,mask in cats.items():
  mask=mask & qc
  print(cat,'n',mask.sum(),end=' ')
  for g in ['HRH1','HRH2','HRH3','HRH4']:
   v=expr(g)[mask]; print(g,str((v>0).sum())+'/'+str(len(v)),end=' ')
   out.append([f.split('/')[-1],cat,g,len(v),int((v>0).sum()),int(v.sum())])
  print()
pd.DataFrame(out,columns=['sample','marker_group','gene','cells','detected','counts']).to_csv('/app/analysis/tables/singlecell.csv',index=False)
