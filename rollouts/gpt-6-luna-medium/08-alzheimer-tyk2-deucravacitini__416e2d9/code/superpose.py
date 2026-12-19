from Bio.PDB import PDBParser,Superimposer,NeighborSearch
from Bio.SeqUtils import seq1
from Bio import Align
from Bio.Align import substitution_matrices
import numpy as np
p=PDBParser(QUIET=True)
def residues(c):return [r for r in c if r.id[0]==' ' and 'CA' in r]
a=p.get_structure('a','/app/data/raw/6NZP.pdb')[0]['A']
lig=[t for r in a if r.resname=='LB7' for t in r if t.element!='H']
ra=residues(a)
al=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-0.5)
for pdb in ['4L00','5WIJ']:
 b=p.get_structure('b','/app/data/raw/'+pdb+'.pdb')[0]['A'];rb=residues(b)
 seq=lambda rs: ''.join(seq1(r.resname) for r in rs)
 aln=al.align(seq(ra),seq(rb))[0]
 pairs=[(ra[i],rb[j]) for (s,e),(u,v) in zip(aln.aligned[0],aln.aligned[1]) for i,j in zip(range(s,e),range(u,v))]
 # Restrict fit to aligned pseudokinase domain residues in reference.
 sup=Superimposer();sup.set_atoms([x['CA'] for x,y in pairs],[y['CA'] for x,y in pairs])
 rot,tran=sup.rotran
 # transform reference ligand into homolog frame
 coords=[(t.coord-tran)@rot.T for t in lig]
 atoms=[t for r in rb for t in r if t.element!='H']
 ds=np.linalg.norm(np.array(coords)[:,None,:]-np.array([t.coord for t in atoms])[None,:,:],axis=2)
 print(pdb,'aligned CA',len(pairs),'RMSD',round(sup.rms,3),'min ligand-protein distance',round(float(ds.min()),3),'pairs <2A',int((ds<2).sum()),'pairs <3A',int((ds<3).sum()))
