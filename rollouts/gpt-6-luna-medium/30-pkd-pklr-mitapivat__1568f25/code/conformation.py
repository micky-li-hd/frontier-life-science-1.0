import numpy as np
from Bio.PDB import PDBParser,Superimposer
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from pathlib import Path
import collections
D=Path('proof/raw'); seq=''.join((D/'sequence.txt').read_text().splitlines()[1:])
al=PairwiseAligner(); al.mode='local'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-5; al.extend_gap_score=-.5
p=PDBParser(QUIET=True)
chains={}
for id in ['8XFD','2VGB','14CK','4IMA']:
 model=p.get_structure(id,str(D/'pdb'/(id+'.pdb')))[0]
 print(id,'hetero',dict(collections.Counter(r.resname for c in model for r in c if r.id[0]!=' ')))
 for c in model:
  rs=[r for r in c if r.id[0]==' ' and 'CA' in r]
  if len(rs)<400:continue
  cs=''.join(seq1(r.resname) for r in rs); a=al.align(seq,cs)[0]
  m={i+1:rs[j]['CA'] for (s,e),(t,u) in zip(*a.aligned) for i,j in zip(range(s,e),range(t,u)) if seq[i]==cs[j]}
  chains[id+c.id]=m
def compare(x,y):
 a,b=chains[x],chains[y]
 core=[i for i in range(230,351) if i in a and i in b]
 dom=[i for i in range(116,219) if i in a and i in b]
 sup=Superimposer();sup.set_atoms([a[i] for i in core],[b[i] for i in core]);rot,tr=sup.rotran
 def rms(ids):
  v=np.array([a[i].coord for i in ids]);w=np.array([b[i].coord for i in ids])@rot+tr
  return np.sqrt(np.mean(np.sum((v-w)**2,axis=1)))
 return len(core),len(dom),round(sup.rms,2),round(float(rms(dom)),2)
for x,y in [('8XFDA','8XFDB'),('8XFDB','8XFDD'),('2VGBA','2VGBC'),('8XFDB','2VGBA'),('8XFDD','2VGBC'),('14CKA','2VGBA'),('4IMAA','2VGBA')]:
 print(x,y,'core n, B n, core RMSD, B RMSD after core fit',compare(x,y))
