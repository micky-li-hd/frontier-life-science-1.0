from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SVDSuperimposer import SVDSuperimposer
from Bio.Align import PairwiseAligner
import numpy as np

AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def residues(ch): return [r for r in ch if is_aa(r)]
def seq(ch): return ''.join(AA3.get(r.resname,'X') for r in residues(ch))
def heavy(res): return [a for a in res if a.element!='H']
def map_positions(a,b):
 al=PairwiseAligner(); al.mode='global'; al.substitution_matrix=None
 al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-10; al.extend_gap_score=-0.5
 x=al.align(seq(a),seq(b))[0]
 ra=residues(a); rb=residues(b); mp={}; inv={}
 for (s1,e1),(s2,e2) in zip(*x.aligned):
  for i,j in zip(range(s1,e1),range(s2,e2)):
   mp[ra[i].id[1]]=rb[j].id[1]; inv[rb[j].id[1]]=ra[i].id[1]
 return mp,inv,x

ref=PDBParser(QUIET=True).get_structure('ref','data/raw/rcsb/4OGY.pdb')[0]
refa=ref['A']; refby={r.id[1]:r for r in residues(refa)}
for pdb,agchain,pchain in [('5F8T','A','P'),('6A8O','A','P')]:
 st=PDBParser(QUIET=True).get_structure(pdb,f'data/raw/rcsb/{pdb}.pdb')[0]
 ag=st[agchain]; pep=st[pchain]
 mp,inv,alignment=map_positions(refa,ag)
 print('\n',pdb,'aligned blocks',alignment.aligned,'score',alignment.score)
 print('catalytic map ref->other',[(p,mp.get(p)) for p in [434,483,572,578,599,609]])
 common=[p for p,q in mp.items() if 'CA' in refby[p] and 'CA' in next(r for r in residues(ag) if r.id[1]==q)]
 agby={r.id[1]:r for r in residues(ag)}
 fixed=np.array([refby[p]['CA'].coord for p in common]); moving=np.array([agby[mp[p]]['CA'].coord for p in common])
 sup=SVDSuperimposer(); sup.set(fixed,moving); sup.run(); rot,tran=sup.get_rotran()
 print('common CA',len(common),'RMSD',round(sup.get_rms(),3))
 print('peptide residues',[(r.id[1],r.resname) for r in residues(pep)])
 for pos in [434,483,572,578,599,609]:
  q=mp.get(pos)
  if q is None or q not in agby: print(pos,'missing map'); continue
  ar=agby[q]; best=999; bp=None
  for pr in residues(pep):
   for a in heavy(ar):
    for b in heavy(pr):
     d=np.linalg.norm(a.coord-b.coord)
     if d<best: best=d; bp=(pr.id[1],pr.resname,b.name,a.name)
  print('ref cat',pos,'other',q,AA3.get(ar.resname),'min peptide dist',round(best,2),bp)
 abatoms=[(a,r) for c in ['H','L'] for r in residues(ref[c]) for a in heavy(r)]
 clashes=[]
 for pr in residues(pep):
  for a in heavy(pr):
   xyz=np.dot(a.coord,rot)+tran
   for b,br in abatoms:
    d=float(np.linalg.norm(xyz-b.coord))
    if d<=4.0: clashes.append((d,pr.id[1],pr.resname,a.name,br.parent.id,br.id[1],br.resname,b.name))
 print('transformed peptide-antibody atom pairs <=4A:',len(clashes),' <2A:',sum(d<2 for d,*_ in clashes),' <3A:',sum(d<3 for d,*_ in clashes))
 for row in sorted(clashes)[:25]: print(f'{row[0]:.2f} peptide {row[1]}{row[2]} {row[3]} -- {row[4]}:{row[5]}{row[6]} {row[7]}')
