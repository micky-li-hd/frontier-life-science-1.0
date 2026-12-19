from Bio.PDB import MMCIFParser, Polypeptide
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import json,numpy as np
s=MMCIFParser(QUIET=True).get_structure('s','/app/data/raw/6UMG.cif')[0]
seqs=json.load(open('/app/data/raw/erenumab_sequences.json'))
refs=[json.load(open('/app/data/raw/'+a+'.json'))['sequence']['value'] for a in ['Q16602','O60894']]
def seq(c): return ''.join(seq1(r.resname) for r in c if r.id[0]==' ')
def match(a,b):
 from Bio.Align import PairwiseAligner
 al=PairwiseAligner(); al.match_score=2; al.mismatch_score=-2; al.open_gap_score=-5; al.extend_gap_score=-1
 return al.score(a,b)
labels={}
for c in s:
 q=seq(c); scores=[match(q,r) for r in [seqs[0],seqs[2],*refs]]
 lab=['heavy','light','CALCRL','RAMP1'][int(np.argmax(scores))]
 labels[c.id]=lab
 print('chain',c.id,'length',len(q),'label',lab,'scores',scores)
def atoms(c): return [a for a in c.get_atoms() if a.element not in ['H','D'] and a.get_parent().id[0]==' ']
for i,c in enumerate(s):
 for d in list(s)[i+1:]:
  if labels[c.id] in ['heavy','light'] and labels[d.id] in ['CALCRL','RAMP1']:
   aa,bb=atoms(c),atoms(d)
   tree=cKDTree([a.coord for a in bb]); ds,idx=tree.query([a.coord for a in aa])
   pairs=tree.query_ball_point([a.coord for a in aa],4.0)
   res=set(); residues=set(); count=0
   for a,inds in zip(aa,pairs):
    for j in inds:
     b=bb[j]; count+=1
     res.add((a.parent.id[1],a.parent.resname,b.parent.id[1],b.parent.resname))
   print('interface',c.id,d.id,labels[c.id],labels[d.id],'min_A',round(float(ds.min()),2),'atom_pairs_4A',count,'residue_pairs',len(res))
   if count: print('residues receptor',sorted(set((v[2],v[3]) for v in res)))
