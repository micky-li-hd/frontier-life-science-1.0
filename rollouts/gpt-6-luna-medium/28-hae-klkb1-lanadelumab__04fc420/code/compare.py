from Bio import SeqIO
from Bio.PDB import PDBParser,Superimposer
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner,substitution_matrices
from scipy.spatial import cKDTree
import numpy as np,json,collections
p=PDBParser(QUIET=True)
def model(id):return p.get_structure(id,'analysis/raw/'+id+'.pdb')[0]
def atoms(c):return [a for r in c if r.id[0]==' ' for a in r if a.element not in ('H','D')]
def xyz(a):return np.array([x.coord for x in a])
def rs(c):return [r for r in c if r.id[0]==' ' and 'CA' in r]
def seq(r):return ''.join(seq1(x.resname,custom_map={'UNK':'X'}) for x in r)
def lab(a):return f'{a.parent.resname}{a.parent.id[1]}'
al=PairwiseAligner();al.mode='local';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-0.5
s=json.load(open('analysis/raw/lanadelumab_sequences.json'))
pdbseq={r.id.split(':')[-1]:str(r.seq) for r in SeqIO.parse('analysis/raw/4OGY.pdb','pdb-seqres')}
for ch,sub in [('H',0),('L',2)]:
 a=al.align(pdbseq[ch],s[sub]['sequence'])[0];i,j=a.indices
 matches=sum(pdbseq[ch][x]==s[sub]['sequence'][y] for x,y in zip(i,j) if x>=0 and y>=0)
 print('GSRS match',ch,'aligned',sum((i>=0)&(j>=0)),'identical',matches,'PDB seqres length',len(pdbseq[ch]))
m=model('4OGY'); ref=rs(m['A']); ab=[a for c in 'HL' for a in atoms(m[c])]
d,_=cKDTree(xyz(ab)).query(xyz(atoms(m['A'])))
contact={a.parent.id[1] for a,v in zip(atoms(m['A']),d) if v<=5}
for pid,ch in [('1ZHM','A'),('6B74','B'),('1A3B','H'),('1FAX','A'),('9VWT','A')]:
 mod=model(pid); mob=rs(mod[ch]);a=al.align(seq(ref),seq(mob))[0];ix,iy=a.indices
 mapping={ref[i].id[1]:(mob[j].id[1],seq1(ref[i].resname),seq1(mob[j].resname)) for i,j in zip(ix,iy) if i>=0 and j>=0}
 shared=[mapping[n] for n in contact if n in mapping]
 print('interface identity',pid,'identical',sum(x==y for n,x,y in shared),'mapped',len(shared),'of',len(contact))
 if pid=='9VWT':
  pairs=[(ref[i]['CA'],mob[j]['CA']) for i,j in zip(ix,iy) if i>=0 and j>=0];keep=pairs
  for _ in range(5):
   sup=Superimposer();sup.set_atoms([x for x,y in keep],[y for x,y in keep]);rot,tran=sup.rotran
   keep=[(x,y) for x,y in pairs if np.linalg.norm(x.coord-(y.coord@rot+tran))<3]
  sup=Superimposer();sup.set_atoms([x for x,y in keep],[y for x,y in keep]);rot,tran=sup.rotran
  peptide=atoms(mod['B']);dist,_=cKDTree(xyz(ab)).query(xyz(peptide)@rot+tran)
  print('peptide overlay',len(keep),'RMSD',round(sup.rms,2),'peptide atoms',len(peptide),'within 2A',sum(dist<2),'within 5A',sum(dist<5),'minimum',round(float(min(dist)),2))
for pid in ['7QOX','7QOT']:
 mod=model(pid);a=atoms(mod['A']);b=atoms(mod['C']);dist,_=cKDTree(xyz(b)).query(xyz(a))
 print('heavy chain KNG1 contact',pid,'target atoms',len(a),'within 5A',sum(dist<=5),'target residues',len({x.parent.id for x,d in zip(a,dist) if d<=5}),'minimum',round(float(min(dist)),2))
