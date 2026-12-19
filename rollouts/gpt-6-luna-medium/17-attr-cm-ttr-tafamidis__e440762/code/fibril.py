import contextlib,io,sys,json
sys.path.insert(0,'/app/analysis')
with contextlib.redirect_stdout(io.StringIO()):
 from structure import read,assembly
from Bio.SeqUtils import seq1
from Bio.SVDSuperimposer import SVDSuperimposer
import numpy as np
ref=json.load(open('/app/data/raw/TTR.json'))['sequence']['value'][20:]
for id in ['8G9R','8GBR','8E7D','6SDZ']:
 d,atoms=read(id)
 chains=sorted(set(a[0] for a in atoms if a[5]=='ATOM'))
 def get(ch):
  return {a[3]: (seq1(a[1]),a[4]) for a in atoms if a[0]==ch and a[2]=='CA' and a[5]=='ATOM'}
 a,b=map(get,chains[:2])
 shared=sorted(set(a)&set(b))
 matches=[k for k in a if 1<=k<=len(ref) and a[k][0]==ref[k-1]]
 mismatches=[(k,ref[k-1],a[k][0]) for k in a if 1<=k<=len(ref) and a[k][0]!=ref[k-1]]
 delta=np.array([b[k][1]-a[k][1] for k in shared])
 print(id,'organ',d.get('_entity_src_nat.pdbx_organ'), 'CA',len(a),'WT matches',len(matches),'mismatches',mismatches,'adjacent chain',chains[:2],'median CA separation',round(float(np.median(np.linalg.norm(delta,axis=1))),3),'median displacement norm',round(float(np.linalg.norm(np.median(delta,axis=0))),3))
def ca(id,ch):
 d,ats=read(id)
 return {a[3]:a[4] for a in ats if a[0]==ch and a[2]=='CA' and a[5]=='ATOM'}
a=ca('3TCT','A')
for id in ['1F41','1TTA']:
 b=ca(id,'A');k=sorted(set(a)&set(b))
 s=SVDSuperimposer();s.set(np.array([a[i] for i in k]),np.array([b[i] for i in k]));s.run()
 print('3TCT vs',id,'chain A shared CA',len(k),'RMSD',round(s.get_rms(),3))
