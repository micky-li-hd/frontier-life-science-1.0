from Bio.PDB import PDBParser,Superimposer,Polypeptide
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.SeqUtils import seq1
import numpy as np,json
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
from meeko import PDBQTMolecule,RDKitMolCreate
parser=PDBParser(QUIET=True)
ref=parser.get_structure('ref','5L4Q.pdb')[0]['A']
src=parser.get_structure('src','4W9X.pdb')[0]['A']
def residues(c):return [r for r in c if r.id[0]==' ' and 'CA' in r]
a,b=residues(ref),residues(src)
seq=lambda rr: ''.join(seq1(r.resname) for r in rr)
al=PairwiseAligner();al.mode='local';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
z=al.align(seq(a),seq(b))[0]
pairs=list(zip(*z.indices[:,np.all(z.indices>=0,axis=0)]))
print('aligned pairs',len(pairs))
for iteration in range(5):
 sup=Superimposer();sup.set_atoms([a[i]['CA'] for i,j in pairs],[b[j]['CA'] for i,j in pairs])
 rot,tran=sup.rotran
 distances=np.array([np.linalg.norm(a[i]['CA'].coord-(b[j]['CA'].coord@rot+tran)) for i,j in pairs])
 print('fit',iteration,'n',len(pairs),'RMSD',sup.rms)
 keep=[p for p,d in zip(pairs,distances) if d<3.0]
 if len(keep)==len(pairs):break
 pairs=keep
lig=[r for r in src if r.resname=='3JW'][0]
atoms=[x for x in lig if x.element!='H']
xyz=np.array([x.coord for x in atoms])@rot+tran
prot=[x for r in a for x in r if x.element!='H']
px=np.array([x.coord for x in prot])
d=np.linalg.norm(xyz[:,None,:]-px[None,:,:],axis=2)
print('transferred pose nearest protein distance',d.min(),'atom pairs <2A',(d<2).sum(),'pairs <4A',(d<4).sum())
sm=json.load(open('drug.json'))['PropertyTable']['Properties'][0]['SMILES']
template=Chem.MolFromSmiles(sm)
# Preserve original PDB atom ordering in the coordinate transfer.
original={x.name:pos for x,pos in zip(atoms,xyz)}
with open('transferred.pdb','w') as f:
 for line in open('4W9X.pdb'):
  if line.startswith('HETATM') and line[17:20]=='3JW' and line[12:16].strip() in original:
   pos=original[line[12:16].strip()]
   f.write(line[:30]+''.join(f'{v:8.3f}' for v in pos)+line[54:])
p=Chem.MolFromPDBFile('transferred.pdb',removeHs=True)
p=AllChem.AssignBondOrdersFromTemplate(template,p)
q=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file('drug_poses.pdbqt',skip_typing=True))[0]
print('transferred vs docked heavy atom RMSD',rdMolAlign.CalcRMS(Chem.RemoveHs(q),p))
