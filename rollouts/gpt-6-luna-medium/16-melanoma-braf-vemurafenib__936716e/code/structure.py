from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
import numpy as np
for code in ['3OG7','4RZV','5HES']:
 s=PDBParser(QUIET=True).get_structure(code,'/app/data/raw/'+code+'.pdb')
 model=s[0]
 lig=[r for c in model for r in c if r.resname=='032']
 print(code,'ligands',[(r.parent.id,r.id[1]) for r in lig])
 for r in lig:
  chain=r.parent
  if code!='5HES': print('residue 600',chain[600].resname if 600 in chain else 'missing')
  la=[a for a in r if a.element!='H']
  pa=[a for res in chain if res.id[0]==' ' for a in res if a.element!='H']
  D=cdist([a.coord for a in la],[a.coord for a in pa])
  close=np.where(D<4)
  residues=sorted(set((pa[j].parent.id[1],pa[j].parent.resname) for j in close[1]))
  print('chain',chain.id,'ligand atoms',len(la),'pairs <4 A',len(close[0]),'residues',residues)
  polar=[(la[i].name,pa[j].parent.resname,pa[j].parent.id[1],pa[j].name,round(D[i,j],2)) for i,j in zip(*np.where(D<3.5)) if la[i].element in ['N','O'] and pa[j].element in ['N','O']]
  print('N/O pairs <3.5 A',polar)
from Bio.PDB import Superimposer
parser=PDBParser(QUIET=True)
m=parser.get_structure('mut','/app/data/raw/3OG7.pdb')[0]['A']
w=parser.get_structure('wt','/app/data/raw/4RZV.pdb')[0]['A']
common=[i for i in range(450,720) if i in m and i in w and 'CA' in m[i] and 'CA' in w[i]]
sup=Superimposer()
sup.set_atoms([m[i]['CA'] for i in common],[w[i]['CA'] for i in common])
rot,tran=sup.rotran
lm=next(r for r in m if r.resname=='032')
lw=next(r for r in w if r.resname=='032')
names=sorted(set(a.name for a in lm)&set(a.name for a in lw))
dif=np.array([lm[n].coord-(lw[n].coord@rot+tran) for n in names])
print('CA common',len(common),'CA RMSD',round(sup.rms,3),'ligand matched names',len(names),'ligand RMSD after CA fit',round(np.sqrt((dif**2).sum(1).mean()),3))
for c in [m,w]:
 l=next(r for r in c if r.resname=='032')
 print('ligand mean B',round(np.mean([a.bfactor for a in l]),2),'occupancy range',min(a.occupancy for a in l),max(a.occupancy for a in l),'600 present',600 in c)
 if 600 in c: print('min 600 ligand distance',round(min(a-b for a in c[600] for b in l),2))
