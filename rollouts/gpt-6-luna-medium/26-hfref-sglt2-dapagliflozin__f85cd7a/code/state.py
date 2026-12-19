from Bio.PDB import MMCIFParser
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import label
m=MMCIFParser(QUIET=True).get_structure('s','/app/analysis/8HEZ.cif')
c=m[0]['A']
ca=lambda n:c[n]['CA'].coord
vec=[]
for start,end,sign in [(64,85,1),(94,114,-1),(137,166,1),(174,195,-1),(276,295,1),(310,331,-1),(376,406,1),(425,446,-1),(452,477,1),(483,505,-1),(524,547,1)]:
 try: vec.append(sign*(ca(end)-ca(start)))
 except KeyError: pass
axis=np.mean([v/np.linalg.norm(v) for v in vec],axis=0);axis/=np.linalg.norm(axis)
axis=-axis # orient towards extracellular glycan
e1=np.cross(axis,[1,0,0]);e1/=np.linalg.norm(e1);e2=np.cross(axis,e1)
basis=np.array([e1,e2,axis])
lig=np.mean([a.coord for a in m.get_atoms() if a.get_parent().resname=='LE6'],axis=0)
xyz=np.array([a.coord for a in c.get_atoms() if a.get_parent().id[0]==' ' and a.element!='H'])
xyz=(xyz-lig)@basis.T
tree=cKDTree(xyz)
step=0.75
gr=np.arange(-15,15.01,step); zz=np.arange(-24,24.01,step)
X,Y,Z=np.meshgrid(gr,gr,zz,indexing='ij')
pts=np.stack([X,Y,Z],axis=-1)
d=tree.query(pts.reshape(-1,3))[0].reshape(X.shape)-1.7
for rad in [0.8,1.0,1.4,1.8,2.0]:
 free=(d>=rad)&(X**2+Y**2<=15**2)
 labs,n=label(free)
 mid=tuple(np.argmin(abs(g)) for g in [gr,gr,zz])
 l=labs[mid]
 print('probe',rad,'center clearance',round(float(d[mid]),2),'center connected extracellular',bool(l and np.any(labs[:,:,-1]==l)),'cytoplasm',bool(l and np.any(labs[:,:,0]==l)))
from scipy.ndimage import binary_propagation
ligatoms=np.array([a.coord for a in m.get_atoms() if a.get_parent().resname=='LE6'])
lt=cKDTree(ligatoms)
near=lt.query(pts.reshape(-1,3)@basis+lig)[0].reshape(X.shape)
for rad in [1.0,1.4,1.8]:
 free=(d>=rad)&(X**2+Y**2<=15**2)
 labs,n=label(free)
 for side,sl in [('outer',labs[:,:,-1]),('inner',labs[:,:,0])]:
  ids=set(sl.ravel())-{0}; mask=np.isin(labs,list(ids))
  print(rad,side,'nearest ligand atom to connected probe center',round(float(near[mask].min()),2),'grid points within 4A',int(np.sum(mask&(near<4))))
for name in ['NAG','NA','LE6']:
 aa=[a.coord for a in m.get_atoms() if a.get_parent().resname==name]
 print(name,'mean axial position',round(float(((np.mean(aa,axis=0)-lig)@axis)),2) if aa else '-')
for n in [45,63,86,93,115,136,167,173,196,217,218,275,296,309,332,375,407,424,447,451,478,482,506,523,548]:
 if n in c and 'CA' in c[n]: print(n,round(float((ca(n)-lig)@axis),1),end='; ')
print()
