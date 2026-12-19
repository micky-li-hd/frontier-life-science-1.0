from Bio.PDB import MMCIFParser, Superimposer
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree
import numpy as np
def chain(id,c):
 return MMCIFParser(QUIET=True).get_structure(id,'/app/data/raw/'+id+'.cif')[0][c]
def residues(c):
 return [r for r in c if r.id[0]==' ' and 'CA' in r]
def atoms(c):
 return [a for r in c if r.id[0]==' ' for a in r if a.element not in ['H','D']]
def xyz(a): return np.array([x.coord for x in a])
def contacts(c,d):
 a,b=atoms(c),atoms(d); t=cKDTree(xyz(b)); pairs=t.query_ball_point(xyz(a),4.0)
 return len([(i,j) for i,js in enumerate(pairs) for j in js]),sorted(set(a[i].get_parent().id[1] for i,js in enumerate(pairs) if js))
ref=chain('6WGL','C')
for ab in ['A','B']:
 n,rs=contacts(ref,chain('6WGL',ab));print('6WGL receptor vs',ab,'atom pairs <=4A',n,'receptor residues',rs)
for id,lig in [('1IAR','A'),('3BPO','A'),('3BPN','A')]:
 mov=chain(id,'B'); x,y=residues(ref),residues(mov)
 seq=lambda rs: ''.join(seq1(r.resname) for r in rs)
 al=PairwiseAligner();al.mode='local';al.match_score=2;al.mismatch_score=-2;al.open_gap_score=-8;al.extend_gap_score=-1
 a=al.align(seq(x),seq(y))[0]; ix,iy=a.indices
 pairs=[(x[i]['CA'],y[j]['CA']) for i,j in zip(ix,iy) if i>=0 and j>=0 and x[i].resname==y[j].resname]
 for _ in range(5):
  s=Superimposer();s.set_atoms([p for p,q in pairs],[q for p,q in pairs]);rot,tr=s.rotran
  ds=np.array([np.linalg.norm(q.coord@rot+tr-p.coord) for p,q in pairs])
  if ds.max()<3:break
  pairs=[v for v,d in zip(pairs,ds) if d<3]
 s=Superimposer();s.set_atoms([p for p,q in pairs],[q for p,q in pairs]);rot,tr=s.rotran
 la=atoms(chain(id,lig)); aa=atoms(chain('6WGL','A'))+atoms(chain('6WGL','B'))
 pos=xyz(la)@rot+tr; dist,idx=cKDTree(xyz(aa)).query(pos)
 print(id,'CA matched',len(pairs),'RMSD',round(s.rms,2),'ligand atoms',len(la),'nearest antibody <2A',int((dist<2).sum()),'<4A',int((dist<4).sum()),'minimum',round(dist.min(),2))
 print('native ligand receptor contacts',contacts(mov,chain(id,lig))[0])
