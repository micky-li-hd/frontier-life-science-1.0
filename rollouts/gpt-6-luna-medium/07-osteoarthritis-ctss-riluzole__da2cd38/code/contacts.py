from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
import numpy as np
from scipy.spatial.distance import cdist
lines=open('2F1G.pdb').readlines()
liglines=[l for l in lines if l.startswith('HETATM') and l[17:20]=='GNF' and l[21]=='A']
ref=Chem.MolFromPDBBlock(''.join(liglines)+'END\n',sanitize=False,removeHs=True)
ref=AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(Chem.SDMolSupplier('GNF.sdf')[0]),ref)
pose=Chem.MolFromMolFile('GNF_pose.mol',removeHs=True)
print('GNF fixed frame RMSD',rdMolAlign.CalcRMS(pose,ref))
rec=[l for l in lines if l.startswith('ATOM  ') and l[21]=='A' and l[16] in ' A' and l[76:78].strip()!='H']
r=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in rec])
for label in ['GNF','riluzole','positional_isomer']:
 m=Chem.MolFromMolFile(label+'_pose.mol',removeHs=True)
 x=m.GetConformer().GetPositions();d=cdist(x,r)
 print(label,'nearest atom CYS25 SG',min((d[:,i].min() for i,l in enumerate(rec) if l[17:20]=='CYS' and l[22:26].strip()=='25' and l[12:16].strip()=='SG'),default=None))
 print('contacts <4A residues',sorted(set(l[17:26].strip() for i,l in enumerate(rec) if d[:,i].min()<4)))
