from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
from rdkit import Chem
from rdkit.Chem import AllChem
import numpy as np
def load(p,lig,chain):
 d=MMCIF2Dict('/app/data/raw/'+p+'.cif')
 keys=['group_PDB','label_comp_id','auth_asym_id','auth_seq_id','label_atom_id','type_symbol','Cartn_x','Cartn_y','Cartn_z']
 a=list(zip(*(d['_atom_site.'+k] for k in keys)))
 prot=[r for r in a if r[0]=='ATOM' and r[2]==chain and r[5]!='H']
 ligs=[r for r in a if r[1]==lig and r[2]==chain and r[5]!='H']
 xyz=lambda rows: np.array([list(map(float,r[6:9])) for r in rows])
 return prot,ligs,xyz(prot),xyz(ligs)
for p,l,c in [('3RZE','D7V','A'),('7DFL','HSM','R'),('8X63','Y5E','B'),('8X64','Y5R','B')]:
 pr,li,x,y=load(p,l,c)
 ds=cdist(x,y)
 near={}
 for i,r in enumerate(pr):
  dist=ds[i].min()
  if dist<4: near[(r[1],r[3])]=min(near.get((r[1],r[3]),100),dist)
 print(p,l,'contacts <4 A',sorted([(k[0]+k[1],round(v,2)) for k,v in near.items()],key=lambda x:x[1]))
 for i,r in enumerate(pr):
  if r[1]=='ASP' and r[4] in ['OD1','OD2'] and ds[i].min()<5:
   j=ds[i].argmin();print(' Asp polar proximity',r[3],r[4],li[j][4],round(ds[i,j],2))
pr,li,x,y=load('3RZE','D7V','A')
# reference tertiary amine and ring centroids from component bond graph
d=MMCIF2Dict('/app/data/raw/D7V_lig.cif')
m=Chem.RWMol(); names=[]
for name,el in zip(d['_chem_comp_atom.atom_id'],d['_chem_comp_atom.type_symbol']):
 if el=='H':continue
 names.append(name);m.AddAtom(Chem.Atom(el))
for a,b,o in zip(d['_chem_comp_bond.atom_id_1'],d['_chem_comp_bond.atom_id_2'],d['_chem_comp_bond.value_order']):
 if a in names and b in names: m.AddBond(names.index(a),names.index(b),{'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE}[o])
m=m.GetMol();Chem.SanitizeMol(m)
lookup={r[4]:v for r,v in zip(li,y)}
ref=np.array([lookup[n] for n in names])
rings=[list(r) for r in m.GetRingInfo().AtomRings() if all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
refpts=np.array([lookup['N1']]+[ref[r].mean(axis=0) for r in rings])
mask=cdist(x,ref).min(axis=1)<8
px=x[mask]
print('reference aromatic rings',len(rings),'pocket atoms',len(px))
# align protonated drug conformers to reference amine and two aromatic centroids
for sm in ['C[NH+](C)CC[C@H](c1ccc(Cl)cc1)c1ccccn1','C[NH+](C)CC[C@@H](c1ccc(Cl)cc1)c1ccccn1']:
 mol=Chem.AddHs(Chem.MolFromSmiles(sm))
 ids=AllChem.EmbedMultipleConfs(mol,numConfs=24,randomSeed=42)
 opt=AllChem.MMFFOptimizeMoleculeConfs(mol,maxIters=300)
 rr=[list(r) for r in mol.GetRingInfo().AtomRings() if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
 ni=next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol()=='N' and a.GetFormalCharge()==1)
 best=None
 for cid,(_,energy) in zip(ids,opt):
  xyz=np.array(mol.GetConformer(cid).GetPositions())
  for order in [rr,rr[::-1]]:
   pts=np.array([xyz[ni]]+[xyz[r].mean(axis=0) for r in order])
   rot,_=Rotation.align_vectors(refpts-refpts.mean(0),pts-pts.mean(0))
   start=rot.apply(xyz)+refpts.mean(0)-rot.apply(pts.mean(0))
   heavy=start[:mol.GetNumHeavyAtoms()]
   hp=np.array([start[ni]]+[start[r].mean(axis=0) for r in order])
   clash=np.maximum(0,3.2-cdist(heavy,px))
   score=float(((hp-refpts)**2).sum()+(clash**2).sum())
   if best is None or score<best[0]: best=(score,cid,energy,heavy,hp,start)
 score,cid,energy,heavy,hp,start=best
 print('drug',sm,'best geometric score',round(score,2),'conformer',cid,'MMFF energy',round(energy,2),'feature offsets',np.round(np.linalg.norm(hp-refpts,axis=1),2),'minimum pocket distance',round(cdist(heavy,px).min(),2))

 # Local relaxation under an explicitly heuristic pocket potential
 ff=AllChem.MMFFGetMoleculeForceField(mol,AllChem.MMFFGetMoleculeProperties(mol),confId=cid)
 asp=np.array([i for i,r in enumerate(pr) if r[1]=='ASP' and r[3]=='107' and r[4] in ['OD1','OD2']])
 aspcoords=x[asp]
 nh=mol.GetNumHeavyAtoms()
 def objective(flat):
  pos=flat.reshape(-1,3)
  tup=tuple(flat)
  e=ff.CalcEnergy(tup)
  grad=np.array(ff.CalcGrad(tup)).reshape(-1,3)
  delta=pos[:nh,None,:]-px[None,:,:]
  dist=np.maximum(np.linalg.norm(delta,axis=2),1e-8)
  overlap=np.minimum(dist-3.4,0)
  gauss=np.exp(-0.5*((dist-4.1)/0.8)**2)
  e+=5*(overlap**2).sum()-0.35*gauss.sum()
  deriv=10*overlap+0.35*gauss*(dist-4.1)/0.8**2
  grad[:nh]+=(deriv[:,:,None]*delta/dist[:,:,None]).sum(axis=1)
  dv=pos[ni]-aspcoords
  dd=np.maximum(np.linalg.norm(dv,axis=1),1e-8)
  salt=np.exp(-0.5*((dd-2.9)/1.2)**2)
  e-=salt_strength*salt.sum()
  grad[ni]+=(salt_strength*salt*(dd-2.9)/1.2**2)@ (dv/dd[:,None])
  return e,grad.ravel()
 for salt_strength in [3,0]:
  res=minimize(objective,start.ravel(),jac=True,method='L-BFGS-B',options={'maxiter':400,'ftol':1e-8})
  pos=res.x.reshape(-1,3)
  print('salt weight',salt_strength,'relaxed heuristic',round(res.fun,2),'converged',res.success,'min pocket distance',round(cdist(pos[:nh],px).min(),2),'amine Asp distance',round(cdist(pos[ni:ni+1],aspcoords).min(),2))
