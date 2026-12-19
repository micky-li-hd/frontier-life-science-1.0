import numpy as np
from Bio.PDB import PDBParser,Superimposer
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
parser=PDBParser(QUIET=True)
a=parser.get_structure('a','2F1G.pdb')[0]['A'];b=parser.get_structure('b','3N4C.pdb')[0]['A']
common=[i for i in range(1,218) if i in a and i in b and 'CA' in a[i] and 'CA' in b[i] and a[i].resname==b[i].resname]
sup=Superimposer();sup.set_atoms([a[i]['CA'] for i in common],[b[i]['CA'] for i in common])
rot,tran=sup.rotran
print('CA alignment',len(common),'RMS',round(sup.rms,3))
def coords(file):
 s=open(file).read().split('ENDMDL')[0]
 mp={}
 for l in s.splitlines():
  if l.startswith(('ATOM','HETATM')) and l[77:79].strip()!='H':
   mp[int(l[6:11])]=[float(l[30:38]),float(l[38:46]),float(l[46:54])]
 return mp
def ordered(file,inp,n):
 mp={}
 for l in open(inp):
  if l.startswith('REMARK INDEX MAP'):
   v=list(map(int,l.split()[3:]));mp.update(zip(v[::2],v[1::2]))
 c=coords(file)
 return np.array([c[mp[i+1]] for i in range(n)])
def rms(x,y):return np.sqrt(np.mean(np.sum((x-y)**2,axis=1)))
n=Chem.SDMolSupplier('riluzole.sdf')[0].GetNumHeavyAtoms()
x=ordered('riluzole_123_ex32.out.pdbqt','riluzole.pdbqt',n)
ys=[ordered(f'second/riluzole_{seed}.out.pdbqt','second/riluzole.pdbqt',n) for seed in [123,456,789]]
for seed,y in zip([123,456,789],ys):
 print('riluzole 2F1G ex32 vs 3N4C ex8',seed,'RMS',round(rms(x,y@rot+tran),3))
ls=[l for l in open('3N4C.pdb') if l.startswith('HETATM') and l[17:20]=='EF3' and l[21]=='A']
ref=Chem.MolFromPDBBlock(''.join(ls)+'END\n',sanitize=False)
ref=AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(Chem.SDMolSupplier('EF3_noh.sdf')[0]),ref)
for seed in [123,456,789]:
 x=ordered(f'second/EF3_{seed}.out.pdbqt','second/EF3.pdbqt',ref.GetNumAtoms())
 m=Chem.Mol(ref)
 for i,v in enumerate(x):m.GetConformer().SetAtomPosition(i,v)
 print('EF3 fixed symmetry RMS',seed,round(rdMolAlign.CalcRMS(m,ref),3))
