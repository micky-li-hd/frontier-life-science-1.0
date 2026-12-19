from Bio.PDB import PDBParser, Superimposer
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy.spatial import cKDTree
import numpy as np,requests,os,csv,collections
parser=PDBParser(QUIET=True)
def load(id):
 path='analysis/raw/'+id+'.pdb'
 if not os.path.exists(path):
  r=requests.get('https://files.rcsb.org/download/'+id+'.pdb',timeout=60);r.raise_for_status();open(path,'wb').write(r.content)
 return parser.get_structure(id,path)[0]
def atoms(chain):
 return [a for r in chain for a in r if a.element not in ('H','D') and r.id[0]==' ']
def xyz(a):return np.array([x.coord for x in a])
def label(a):
 r=a.parent;return f'{r.resname}{r.id[1]}{r.id[2].strip()}'
for id,pairs in [('4OGY',[('A','HL'),('B','MN')]),('4OGX',[('A','HL')])]:
 m=load(id)
 for c,ab in pairs:
  t=atoms(m[c]); b=[a for ch in ab for a in atoms(m[ch])]
  d,idx=cKDTree(xyz(b)).query(xyz(t))
  neighborhoods=cKDTree(xyz(t)).query_ball_tree(cKDTree(xyz(b)),5)
  pairs2=[(t[i],b[j]) for i,js in enumerate(neighborhoods) for j in js]
  res=collections.defaultdict(lambda:float('inf'))
  for a,z in pairs2:
   k=(label(a),z.parent.parent.id,label(z));res[k]=min(res[k],float(a-z))
  with open(f'analysis/tables/{id}_{c}_contacts.csv','w') as f:
   w=csv.writer(f);w.writerow(['target','antibody_chain','antibody_residue','min_A']);w.writerows([(*k,round(v,2)) for k,v in sorted(res.items())])
  print(id,c,ab,'atom pairs <=5A',len(pairs2),'residue pairs',len(res),'target residues',len(set(k[0] for k in res)),'min',round(float(min(d)),2))
  for n in [434,483,578]:
   aa=[a for a in t if a.parent.id[1]==n]
   if aa:
    ds,ii=cKDTree(xyz(b)).query(xyz(aa));k=int(np.argmin(ds))
    print(' catalytic',label(aa[k]),aa[k].name,'nearest',b[ii[k]].parent.parent.id,label(b[ii[k]]),round(float(ds[k]),2))
# Align homolog catalytic domains to KLKB1; measure proximity of fixed antibody to homolog surface.
ref=load('4OGY')
def residues(chain):
 return [r for r in chain if r.id[0]==' ' and 'CA' in r]
def seq(rs):return ''.join(seq1(r.resname,custom_map={'UNK':'X'}) for r in rs)
rr=residues(ref['A'])
al=PairwiseAligner();al.mode='local';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-0.5
ab=[a for ch in 'HL' for a in atoms(ref[ch])]
for pid,ch in [('1ZHM','A'),('6B74','B'),('1A3B','H'),('1FAX','A')]:
 try:
  m=load(pid); mob=residues(m[ch]); aln=al.align(seq(rr),seq(mob))[0]
  ix,iy=aln.indices; pairs=[(rr[i]['CA'],mob[j]['CA']) for i,j in zip(ix,iy) if i>=0 and j>=0]
  keep=pairs
  for _ in range(5):
   sup=Superimposer();sup.set_atoms([a for a,b in keep],[b for a,b in keep]);rot,tran=sup.rotran
   keep=[(a,b) for a,b in pairs if np.linalg.norm(a.coord-(b.coord@rot+tran))<3.0]
  sup=Superimposer();sup.set_atoms([a for a,b in keep],[b for a,b in keep]);rot,tran=sup.rotran
  ma=atoms(m[ch]); pos=xyz(ma)@rot+tran
  dist,_=cKDTree(xyz(ab)).query(pos)
  print('homolog',pid,ch,'aligned',len(pairs),'inliers',len(keep),'RMSD',round(sup.rms,2),'atoms within 2A',int(sum(dist<2)),'within 5A',int(sum(dist<5)),'min',round(float(min(dist)),2))
 except Exception as e: print('ERROR',pid,str(e))
