import gemmi,numpy as np
from pathlib import Path
p=Path('analysis/raw')
st=gemmi.read_structure(str(p/'8ZML.cif'))
b=gemmi.as_refln_blocks(gemmi.cif.read_file(str(p/'8ZML-sf.cif')))[0]
grid=b.transform_f_phi_to_map('pdbx_FWT','pdbx_PHWT',sample_rate=3)
arr=np.array(grid,copy=False); mu=arr.mean(); sd=arr.std()
print('grid',arr.shape,'mean sd',mu,sd)
diff=b.transform_f_phi_to_map('pdbx_DELFWT','pdbx_DELPHWT',sample_rate=3)
dm=np.array(diff,copy=False); dsd=dm.std()
def sample(g,xyz):
 return np.array([g.interpolate_value(g.unit_cell.fractionalize(gemmi.Position(*map(float,x)))) for x in xyz])
rng=np.random.default_rng(42)
for chain in st[0]:
 for res in chain:
  if res.name!='A1D8H': continue
  atoms=list(res); xyz=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in atoms])
  val=(sample(grid,xyz)-mu)/sd
  dv=sample(diff,xyz)/dsd
  shifts=rng.normal(size=(500,3)); shifts/=np.linalg.norm(shifts,axis=1)[:,None]; shifts*=rng.uniform(4,10,size=(500,1))
  null=np.array([((sample(grid,xyz+v)-mu)/sd).mean() for v in shifts])
  print(chain.name,'occupancy',np.mean([a.occ for a in atoms]),'B',np.mean([a.b_iso for a in atoms]),'mean map sigma',val.mean(),'min',val.min(),'difference mean sigma',dv.mean(),'shift null median',np.median(null),'fraction >= observed',np.mean(null>=val.mean()))
