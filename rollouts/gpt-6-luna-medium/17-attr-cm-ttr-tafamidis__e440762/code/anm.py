import contextlib,io,sys
sys.path.insert(0,'/app/analysis')
with contextlib.redirect_stdout(io.StringIO()):
 from structure import assembly
import numpy as np
from scipy.linalg import eigh
from scipy.spatial import cKDTree
d,atoms=assembly('3TCT')
ca=[a for a in atoms if a[5]=='ATOM' and a[2]=='CA']
lig=[a for a in atoms if a[0]=='C:1' and a[1]=='3MI']
x=np.array([a[4] for a in ca]); l=np.array([a[4] for a in lig]); n=len(x)
# Inter-subunit distance extensions in the ligand-bridged chain pair.
pairs=[(i,j) for i,j in cKDTree(x).query_pairs(12) if {ca[i][0],ca[j][0]}=={'A:1','A:2'}]
def hessian(coords,edges):
 H=np.zeros((len(coords)*3,len(coords)*3))
 for i,j,w in edges:
  u=coords[i]-coords[j];u=u/np.linalg.norm(u); b=w*np.outer(u,u)
  a=slice(3*i,3*i+3);c=slice(3*j,3*j+3)
  H[a,a]+=b;H[c,c]+=b;H[a,c]-=b;H[c,a]-=b
 return H
def compliance(coords,edges):
 H=hessian(coords,edges)
 val,vec=eigh(H,check_finite=False)
 keep=val>1e-7
 # projection of pair distance gradients onto modes
 G=np.zeros((len(coords)*3,len(pairs)))
 for k,(i,j) in enumerate(pairs):
  u=x[i]-x[j];u/=np.linalg.norm(u)
  G[3*i:3*i+3,k]=u;G[3*j:3*j+3,k]=-u
 proj=vec[:,keep].T@G
 return float(np.mean(np.sum(proj**2/val[keep,None],axis=0))),int((~keep).sum())
print('CA nodes',n,'ligand nodes',len(l),'interface pairs',len(pairs))
for cutoff in [12,15]:
 edges=[(i,j,1.) for i,j in cKDTree(x).query_pairs(cutoff)]
 base,z=compliance(x,edges)
 print('protein cutoff',cutoff,'apo compliance',round(base,6),'zero modes',z)
 for lc in [8,10]:
  cross=[(i,n+j,1.) for j,p in enumerate(l) for i in cKDTree(x).query_ball_point(p,lc)]
  internal=[(n+i,n+j,10.) for i,j in cKDTree(l).query_pairs(5)]
  for label,ce in [('bridge',cross),('one side',[e for e in cross if ca[e[0]][0]=='A:1'])]:
   v,z=compliance(np.vstack([x,l]),edges+internal+ce)
   print('ligand cutoff',lc,label,'cross edges',len(ce),'compliance',round(v,6),'ratio',round(v/base,6),'zero modes',z)
