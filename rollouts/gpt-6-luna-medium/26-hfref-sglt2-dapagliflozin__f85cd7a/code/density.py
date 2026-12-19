import numpy as np,struct
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
from Bio.PDB import MMCIFParser
b=open('/app/analysis/map.mrc','rb').read()
nx,ny,nz,mode=struct.unpack_from('<4i',b)
cell=np.array(struct.unpack_from('<3f',b,40)); spacing=cell/np.array([nx,ny,nz])
nsym=struct.unpack_from('<i',b,92)[0]
arr=np.frombuffer(b,dtype='<f4',offset=1024+nsym).reshape(nz,ny,nx)
m=MMCIFParser(QUIET=True).get_structure('s','/app/analysis/8HEZ.cif')
lig=[a for a in m.get_atoms() if a.get_parent().resname=='LE6' and a.element!='H']
prot=[a for a in m.get_atoms() if a.get_parent().id[0]==' ' and a.element!='H']
lc=np.array([a.coord for a in lig]);pc=np.array([a.coord for a in prot])
lo=np.floor((lc.min(axis=0)-4)/spacing).astype(int);hi=np.ceil((lc.max(axis=0)+4)/spacing).astype(int)
idx=np.array([(x,y,z) for x in range(lo[0],hi[0]+1) for y in range(lo[1],hi[1]+1) for z in range(lo[2],hi[2]+1)])
xyz=idx*spacing
mask=cKDTree(lc).query(xyz)[0]<3
idx=idx[mask];xyz=xyz[mask];obs=arr[idx[:,2],idx[:,1],idx[:,0]]
sigma=1.2
near=cdist(xyz,pc)<5
px=pc[near.any(axis=0)]
density=lambda coords:np.exp(-cdist(xyz,coords)**2/(2*sigma**2)).sum(axis=1)
pd=density(px);ld=density(lc)
corr=lambda a,b:float(np.corrcoef(a,b)[0,1])
fit=lambda X:np.linalg.lstsq(X,obs,rcond=None)[0]
X=np.column_stack([np.ones(len(obs)),pd]);res=obs-X@fit(X)
Y=np.column_stack([X,ld]);coef=fit(Y);res2=obs-Y@coef
print('spacing',spacing,'voxels',len(obs),'protein corr',corr(obs,pd),'protein+ligand corr',corr(obs,Y@coef),'residual ligand corr',corr(res,ld),'ligand coefficient',coef[-1],'SSE reduction',1-sum(res2**2)/sum(res**2))
rng=np.random.default_rng(42);scores=[]
for rot in Rotation.random(200,random_state=rng).as_matrix():
 alt=(lc-lc.mean(axis=0))@rot+lc.mean(axis=0)
 if cKDTree(pc).query(alt)[0].min()<2:continue
 scores.append(corr(res,density(alt)))
print('sterically filtered rotations',len(scores),'max residual corr',max(scores) if scores else None,'median',np.median(scores) if scores else None)
print('protein coefficient',fit(X)[1], 'joint coefficients',coef.tolist())
scores=[]
for _ in range(300):
 shift=rng.normal(size=3);shift=shift/np.linalg.norm(shift)*rng.uniform(3,8)
 alt=lc+shift
 if cKDTree(pc).query(alt)[0].min()<2:continue
 scores.append(corr(res,density(alt)))
print('filtered translations',len(scores),'max',max(scores) if scores else None,'median',np.median(scores) if scores else None)
# protein-map registration control, sample voxels close to protein elsewhere
pidx=rng.integers(0,len(pc),size=3000)
grid=np.round(pc[pidx]/spacing).astype(int);grid=np.unique(grid,axis=0)
grid=grid[np.all((grid>=0)&(grid<np.array([nx,ny,nz])),axis=1)]
v=arr[grid[:,2],grid[:,1],grid[:,0]]
p_tree=cKDTree(pc)
dist,ind=p_tree.query(grid*spacing,k=12)
pred=np.exp(-dist**2/(2*sigma**2)).sum(axis=1)
print('protein registration corr',corr(v,pred),'voxels',len(v))
rng=np.random.default_rng(42);scores=[];clash=0
for rot in Rotation.random(200,random_state=rng).as_matrix():
 alt=(lc-lc.mean(axis=0))@rot+lc.mean(axis=0)
 clash+=int(cKDTree(pc).query(alt)[0].min()<2)
 scores.append(corr(res,density(alt)))
print('all rotated controls',len(scores),'clashing',clash,'median',np.median(scores),'max',max(scores),'observed',corr(res,ld))
