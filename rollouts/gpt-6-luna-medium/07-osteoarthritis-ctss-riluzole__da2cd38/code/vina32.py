from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
from meeko import MoleculePreparation,PDBQTWriterLegacy
from vina import Vina
import numpy as np
ls=[l for l in open('2F1G.pdb') if l.startswith('HETATM') and l[17:20]=='GNF' and l[21]=='A']
ref=Chem.MolFromPDBBlock(''.join(ls)+'END\n',sanitize=False,removeHs=True)
ref=AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(Chem.SDMolSupplier('GNF.sdf')[0]),ref)
center=ref.GetConformer().GetPositions().mean(axis=0).tolist()
ril=Chem.RemoveHs(Chem.SDMolSupplier('riluzole.sdf')[0])
dec=Chem.MolFromSmiles('Nc1nc2cc(OC(F)(F)F)ccc2s1')
def prep(m,name,embed=True):
 h=Chem.AddHs(m,addCoords=not embed)
 if embed:
  h.RemoveAllConformers()
  assert AllChem.EmbedMolecule(h,randomSeed=67)==0
  AllChem.MMFFOptimizeMolecule(h,maxIters=500)
 setups=MoleculePreparation().prepare(h)
 s,ok,err=PDBQTWriterLegacy.write_string(setups[0],add_index_map=True)
 if not ok:raise ValueError(err)
 open(name+'.pdbqt','w').write(s)
 return s
prep(ref,'GNF_crystal',False)
for n,m in [('GNF',ref),('riluzole',ril),('isomer',dec)]:prep(m,n)
v=Vina(sf_name='vina',cpu=2,seed=123,verbosity=0)
v.set_receptor('receptor.pdbqt')
v.compute_vina_maps(center=center,box_size=[22,22,22])
v.set_ligand_from_file('GNF_crystal.pdbqt');print('crystal score',v.score(),flush=True)
def mapping(s):
 out={}
 for l in s.splitlines():
  if l.startswith('REMARK INDEX MAP'):
   a=list(map(int,l.split()[3:]));out.update(zip(a[::2],a[1::2]))
 return out
def rms(pdbqt,original):
 mp=mapping(original)
 coords={}
 for l in pdbqt.splitlines():
  if l.startswith(('ATOM','HETATM')):
   coords[int(l[6:11])]=[float(l[30:38]),float(l[38:46]),float(l[46:54])]
 x=np.array([coords[mp[i+1]] for i in range(ref.GetNumAtoms())])
 y=ref.GetConformer().GetPositions()
 return np.sqrt(np.mean(np.sum((x-y)**2,axis=1)))
import os
for seed in [int(os.environ.get("SEED",123))]:
 for name in os.environ.get('NAMES','GNF').split(','):
  v=Vina(sf_name='vina',cpu=2,seed=seed,verbosity=0)
  v.set_receptor('receptor.pdbqt')
  v.compute_vina_maps(center=center,box_size=[22,22,22])
  v.set_ligand_from_file(name+'.pdbqt')
  v.dock(exhaustiveness=32,n_poses=5)
  energies=v.energies(n_poses=5)
  out=f'{name}_{seed}_ex32.out.pdbqt';v.write_poses(out,n_poses=5,overwrite=True)
  print(name,seed,'scores',energies[:,0], 'RMS' if name=='GNF' else '',rms(open(out).read().split('ENDMDL')[0],open(name+'.pdbqt').read()) if name=='GNF' else '',flush=True)
