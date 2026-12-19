import sys,struct
sys.path.insert(0,'/app/analysis')
# suppress structure module prints
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
 from structure import read
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
d,atoms=read('3TCT')
lig=np.array([a[4] for a in atoms if a[1]=='3MI' and a[0]=='C'])
prot=cKDTree(np.array([a[4] for a in atoms if a[5]=='ATOM']))
def readmap(f):
 b=open('/app/data/raw/'+f,'rb').read()
 nx,ny,nz,mode=struct.unpack_from('<4i',b)
 mx,my,mz=struct.unpack_from('<3i',b,28)
 cell=np.array(struct.unpack_from('<3f',b,40))
 nsym=struct.unpack_from('<i',b,92)[0]
 assert mode==2 and struct.unpack_from('<3i',b,64)==(1,2,3)
 grid=np.frombuffer(b,dtype='<f4',count=nx*ny*nz,offset=1024+nsym).reshape(nz,ny,nx)
 assert (nx,ny,nz)==(mx,my,mz)
 def sample(x):
  ix=(x/cell*np.array([mx,my,mz])).T[::-1]
  return map_coordinates(grid,ix,order=1,mode='grid-wrap')
 return grid,sample
rng=np.random.default_rng(2026)
shifts=[]
for _ in range(3000):
 v=rng.normal(size=3);v=v/np.linalg.norm(v)*rng.uniform(6,12)
 if prot.query(lig+v)[0].min()>2.4:shifts.append(v)
for f in ['3tct.ccp4','3tct_diff.ccp4']:
 grid,sample=readmap(f)
 obs=sample(lig).mean()
 null=np.array([sample(lig+v).mean() for v in shifts])
 print(f,'grid mean/std',round(float(grid.mean()),3),round(float(grid.std()),3),'ligand atom mean',round(float(obs),3),'translated controls',len(null),'median',round(float(np.median(null)),3),'fraction below observed',round(float(np.mean(null<obs)),3))
