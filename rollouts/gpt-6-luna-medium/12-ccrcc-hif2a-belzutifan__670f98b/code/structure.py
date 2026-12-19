from Bio.PDB import MMCIFParser
from Bio.SeqIO import read
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial.distance import cdist
import numpy as np
s=MMCIFParser(QUIET=True).get_structure('s','analysis/7W80.cif')
m=s[0]; human=str(read('analysis/EPAS1.fasta','fasta').seq)
for c in m:
 print('chain',c.id,'residues',len(c),'ligand',[(r.resname,r.id) for r in c if r.resname=='72Q'])
lig=[r for r in m.get_residues() if r.resname=='72Q'][0]
la=[a for a in lig if a.element!='H']
for c in m:
 residues=[r for r in c if is_aa(r,standard=True)]
 if not residues: continue
 seq=''.join(seq1(r.resname) for r in residues)
 al=PairwiseAligner(); al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-8; al.extend_gap_score=-1
 align=al.align(human,seq)[0]
 mapping={int(b):int(a) for a,b in zip(*align.indices) if a>=0 and b>=0}
 atoms=[a for r in residues for a in r if a.element!='H']
 d=cdist([a.coord for a in la],[a.coord for a in atoms])
 print('chain',c.id,'minimum',round(float(d.min()),2))
 for r in residues:
  aa=[i for i,a in enumerate(atoms) if a.parent==r]
  v=float(d[:,aa].min())
  if v<=4.0:
   idx=residues.index(r); h=mapping.get(idx)
   print(r.resname,r.id[1], 'human',None if h is None else human[h]+str(h+1)+(' MATCH' if seq1(r.resname)==human[h] else ' MISMATCH'),'distance',round(v,2))
