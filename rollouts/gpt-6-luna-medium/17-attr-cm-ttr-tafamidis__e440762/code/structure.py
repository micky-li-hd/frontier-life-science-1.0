from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from rdkit import Chem
from scipy.spatial import cKDTree
from collections import Counter
import numpy as np,json
P='/app/data/raw/'
def read(id):
 d=MMCIF2Dict(P+id+'.cif')
 keys=['group_PDB','label_asym_id','label_comp_id','label_atom_id','label_alt_id','auth_seq_id','type_symbol','Cartn_x','Cartn_y','Cartn_z','occupancy']
 rows=zip(*(d['_atom_site.'+k] for k in keys))
 atoms=[]
 for group,ch,res,atom,alt,num,el,x,y,z,occ in rows:
  if el in ('H','D') or alt not in ('.','A'):continue
  if group=='ATOM' or res=='3MI':
   atoms.append((ch,res,atom,int(num) if num.lstrip('-').isdigit() else 0,np.array([float(x),float(y),float(z)]),group,float(occ)))
 return d,atoms
def assembly(id):
 d,atoms=read(id)
 out=[]
 for j,op in enumerate(d['_pdbx_struct_oper_list.id']):
  if op not in ['1','2']:continue
  m=np.array([[float(d[f'_pdbx_struct_oper_list.matrix[{a}][{b}]'][j]) for b in range(1,4)] for a in range(1,4)])
  v=np.array([float(d[f'_pdbx_struct_oper_list.vector[{a}]'][j]) for a in range(1,4)])
  for ch,res,atom,num,xyz,g,occ in atoms:
   out.append((ch+':'+op,res,atom,num,m@xyz+v,g,occ))
 return d,out
def contacts(id):
 d,atoms=assembly(id)
 prot=[a for a in atoms if a[5]=='ATOM']
 xyz=np.array([a[4] for a in prot]); tree=cKDTree(xyz)
 print(id,'protein chains',Counter(a[0] for a in prot))
 for chain in sorted(set(a[0] for a in atoms if a[1]=='3MI')):
  lig=[a for a in atoms if a[0]==chain and a[1]=='3MI']
  dist,idx=tree.query(np.array([a[4] for a in lig]),k=1)
  pairs=tree.query_ball_point(np.array([a[4] for a in lig]),4.0)
  counts=Counter(prot[i][0] for inds in pairs for i in inds)
  residues=sorted(set((prot[i][0],prot[i][1],prot[i][3]) for inds in pairs for i in inds))
  print('ligand',chain,'atoms',len(lig),'occupancy',sorted(set(a[6] for a in lig)),'nearest range',np.round([dist.min(),dist.max()],2),'pairs <4A by chain',dict(counts))
  print(' residues',residues)
 # heavy atom interface pairs
 pairs=tree.query_pairs(4.5)
 counts=Counter(tuple(sorted((prot[i][0],prot[j][0]))) for i,j in pairs if prot[i][0]!=prot[j][0])
 print('interchain heavy pairs <=4.5A',dict(sorted(counts.items())))
for id in ['3TCT','1F41','1TTA']:
 contacts(id)
# Compare molecular graphs
d=MMCIF2Dict(P+'3MI.cif')
smiles=[v for k,v in zip(d['_pdbx_chem_comp_descriptor.type'],d['_pdbx_chem_comp_descriptor.descriptor']) if k=='SMILES_CANONICAL'][0]
pub=json.load(open(P+'tafamidis.json'))['PropertyTable']['Properties'][0]['ConnectivitySMILES']
print('ligand graph identical',Chem.MolToSmiles(Chem.MolFromSmiles(smiles))==Chem.MolToSmiles(Chem.MolFromSmiles(pub)))
# variant local intersubunit contacts, mature author numbering
for id in ['1F41','1TTC','1TTR']:
 d,atoms=assembly(id); p=[a for a in atoms if a[5]=='ATOM']; tree=cKDTree(np.array([a[4] for a in p]))
 print(id)
 for pos in [30,122]:
  inds=[i for i,a in enumerate(p) if a[3]==pos]
  pairs=[(p[i],p[j]) for i in inds for j in tree.query_ball_point(p[i][4],4.5) if p[i][0]!=p[j][0]]
  print('position',pos,'residues',sorted(set(a[1] for a in p if a[3]==pos)),'interchain pairs',len(pairs),'neighbor residues',len(set((b[0],b[3]) for a,b in pairs)))
# observed fibril sequence by auth numbering
for id in ['8G9R','8GBR','8E7D','6SDZ']:
 d,atoms=read(id)
 chain=sorted(set(a[0] for a in atoms if a[5]=='ATOM'))[0]
 residues={a[3]:seq1(a[1]) for a in atoms if a[0]==chain and a[5]=='ATOM'}
 print(id,'chain',chain,'observed residue count',len(residues),'range',min(residues),max(residues),'positions 30,122',residues.get(30),residues.get(122),'segments', ''.join(residues[k] for k in sorted(residues))[:45])
