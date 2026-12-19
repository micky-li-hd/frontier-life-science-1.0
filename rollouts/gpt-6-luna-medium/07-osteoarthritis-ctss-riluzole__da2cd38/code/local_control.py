import numpy as np
from vina import Vina
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
for pdb,lig,rec,folder,template in [('2F1G.pdb','GNF','receptor.pdbqt','.','GNF.sdf'),('3N4C.pdb','EF3','receptor3.pdbqt','second','EF3_noh.sdf')]:
 ls=[l for l in open(pdb) if l.startswith('HETATM') and l[17:20]==lig and l[21]=='A']
 ref=Chem.MolFromPDBBlock(''.join(ls)+'END\n',sanitize=False)
 ref=AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(Chem.SDMolSupplier(template)[0]),ref)
 center=ref.GetConformer().GetPositions().mean(axis=0).tolist()
 v=Vina(cpu=2,seed=123,verbosity=0);v.set_receptor(rec);v.compute_vina_maps(center=center,box_size=[22]*3)
 inp=folder+'/'+lig+'_crystal.pdbqt';v.set_ligand_from_file(inp)
 before=v.score()[0];after=v.optimize(max_steps=500)[0]
 out=lig+'_native_relaxed.pdbqt';v.write_pose(out,overwrite=True)
 mp={}
 for l in open(inp):
  if l.startswith('REMARK INDEX MAP'):
   a=list(map(int,l.split()[3:]));mp.update(zip(a[::2],a[1::2]))
 coords={}
 for l in open(out):
  if l.startswith('ATOM'):coords[int(l[6:11])]=[float(l[30:38]),float(l[38:46]),float(l[46:54])]
 m=Chem.Mol(ref)
 for i in range(m.GetNumAtoms()):m.GetConformer().SetAtomPosition(i,coords[mp[i+1]])
 print(pdb,'native score',before,'relaxed',after,'fixed symmetry RMS',round(rdMolAlign.CalcRMS(m,ref),3))
