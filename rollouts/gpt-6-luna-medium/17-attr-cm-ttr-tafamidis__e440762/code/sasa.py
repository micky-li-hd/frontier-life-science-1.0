import contextlib,io,sys
sys.path.insert(0,'/app/analysis')
with contextlib.redirect_stdout(io.StringIO()):
 from structure import assembly,read
import numpy as np
from scipy.spatial import cKDTree
d,ats=assembly('3TCT')
lig=[a for a in ats if a[0]=='C:1' and a[1]=='3MI']
prot=[a for a in ats if a[5]=='ATOM']
# Element from atom name for these standard protein/ligand atom names.
r={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'CL':1.75}
def rad(a):
 name=a[2].upper()
 return r['CL' if name.startswith('CL') else name[0]]+1.4
N=960
t=np.arange(N); z=1-2*(t+.5)/N; phi=t*np.pi*(3-np.sqrt(5))
unit=np.stack([np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z],axis=1)
def area(env):
 allats=lig+env;xyz=np.array([a[4] for a in allats]);rr=np.array([rad(a) for a in allats]); tree=cKDTree(xyz)
 total=0
 for i in range(len(lig)):
  pts=xyz[i]+rr[i]*unit
  ids=[j for j in tree.query_ball_point(xyz[i],rr[i]+rr.max()) if j!=i]
  if ids:
   covered=(np.linalg.norm(pts[:,None,:]-xyz[ids][None,:,:],axis=2)<rr[ids]).any(axis=1)
   free=(~covered).sum()
  else:free=N
  total+=4*np.pi*rr[i]**2*free/N
 return total
for name,env in [('ligand alone',[]),('A:1 only',[a for a in prot if a[0]=='A:1']),('A:2 only',[a for a in prot if a[0]=='A:2']),('all protein',prot)]:
 print(name,'ligand SASA A^2',round(area(env),1))
