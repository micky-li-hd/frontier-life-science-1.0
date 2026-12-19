from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
import numpy as np
ls=[l for l in open('2F1G.pdb') if l.startswith('HETATM') and l[17:20]=='GNF' and l[21]=='A']
ref=Chem.MolFromPDBBlock(''.join(ls)+'END\n',sanitize=False,removeHs=True)
ref=AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(Chem.SDMolSupplier('GNF.sdf')[0]),ref)
def rms(pdbqt,orig):
 mp={}
 for l in orig.splitlines():
  if l.startswith('REMARK INDEX MAP'):
   a=list(map(int,l.split()[3:]));mp.update(zip(a[::2],a[1::2]))
 coords={}
 for l in pdbqt.splitlines():
  if l.startswith(('ATOM','HETATM')):
   coords[int(l[6:11])]=[float(l[30:38]),float(l[38:46]),float(l[46:54])]
 m=Chem.Mol(ref);c=m.GetConformer()
 for i in range(m.GetNumAtoms()):c.SetAtomPosition(i,coords[mp[i+1]])
 return rdMolAlign.CalcRMS(m,ref)
for seed in [123,456,789]:
 print(seed,'symmetry corrected fixed RMS',rms(open(f'GNF_{seed}.out.pdbqt').read().split('ENDMDL')[0],open('GNF.pdbqt').read()))
