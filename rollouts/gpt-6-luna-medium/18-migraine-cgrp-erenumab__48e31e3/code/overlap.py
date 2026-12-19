from Bio.PDB import MMCIFParser,Superimposer
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree
import numpy as np
p=MMCIFParser(QUIET=True)
a=p.get_structure('fab','/app/data/raw/6UMG.cif')[0]
b=p.get_structure('lig','/app/data/raw/6E3Y.cif')[0]
def residues(c): return [r for r in c if r.id[0]==' ' and 'CA' in r]
def seq(r): return ''.join(seq1(x.resname) for x in r)
def atoms(c): return [x for x in c.get_atoms() if x.element not in ['H','D'] and x.parent.id[0]==' ']
al=PairwiseAligner(); al.match_score=2; al.mismatch_score=-3; al.open_gap_score=-5; al.extend_gap_score=-1
for fab,rec in [('H','C'),('h','c')]:
 ra,rb=residues(a[rec]),residues(b['R'])
 aln=al.align(seq(ra),seq(rb))[0]
 ix=aln.indices
 pairs=[(ra[i],rb[j]) for i,j in zip(*ix) if i>=0 and j>=0 and seq1(ra[i].resname)==seq1(rb[j].resname) and 30<=ra[i].id[1]<=125]
 sup=Superimposer(); sup.set_atoms([y['CA'] for x,y in pairs],[x['CA'] for x,y in pairs])
 rot,tran=sup.rotran
 print('fit',fab,'n',len(pairs),'rms_A',round(sup.rms,3))
 for fc in ([fab,'L'] if fab=='H' else [fab,'l']):
  f=atoms(a[fc]); xyz=np.array([x.coord for x in f])@rot+tran
  for partner in ['P','N']:
   z=atoms(b[partner]); tree=cKDTree([x.coord for x in z]); dist,_=tree.query(xyz)
   print(fc,'vs',partner,'min_A',round(float(dist.min()),2),'fab_atoms_lt2',sum(dist<2),'lt4',sum(dist<4))
