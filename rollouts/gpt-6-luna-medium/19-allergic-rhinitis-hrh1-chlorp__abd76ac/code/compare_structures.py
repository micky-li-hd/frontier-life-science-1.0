from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
from scipy.spatial.distance import cdist
def ca(p,chain):
 d=MMCIF2Dict('/app/data/raw/'+p+'.cif')
 out={}
 for gr,ch,at,n,x,y,z in zip(*(d['_atom_site.'+k] for k in ['group_PDB','auth_asym_id','label_atom_id','auth_seq_id','Cartn_x','Cartn_y','Cartn_z'])):
  if gr=='ATOM' and ch==chain and at=='CA':
   try:out[int(n)]=np.array([float(x),float(y),float(z)])
   except ValueError:pass
 return out
a=ca('3RZE','A');b=ca('7DFL','R')
common=sorted(set(a)&set(b))
# Restrict to shared receptor transmembrane helices, avoiding fusion and long loops
ranges=[(40,60),(80,103),(118,140),(160,180),(205,230),(397,415),(440,455)]
nums=[n for n in common if any(l<=n<=h for l,h in ranges)]
def fit(nums):
 x=np.array([a[n] for n in nums]);y=np.array([b[n] for n in nums])
 xc=x.mean(0);yc=y.mean(0)
 u,s,v=np.linalg.svd((y-yc).T@(x-xc))
 q=np.eye(3);q[-1,-1]=np.linalg.det(u@v)
 rot=u@q@v
 return rot,xc-yc@rot
for _ in range(4):
 r,t=fit(nums)
 ds=np.array([np.linalg.norm(b[n]@r+t-a[n]) for n in nums])
 nums=[n for n,d in zip(nums,ds) if d<3]
r,t=fit(nums)
print('fit CA count',len(nums),'RMSD',np.sqrt(np.mean([np.sum((b[n]@r+t-a[n])**2) for n in nums])))
for lo,hi in ranges+[(380,396)]:
 ns=[n for n in common if lo<=n<=hi]
 print(lo,hi,'n',len(ns),'CA displacement RMS',round(np.sqrt(np.mean([np.sum((b[n]@r+t-a[n])**2) for n in ns])),2) if ns else None)
