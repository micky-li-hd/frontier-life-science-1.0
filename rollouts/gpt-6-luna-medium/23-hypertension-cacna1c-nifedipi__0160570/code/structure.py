from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO, pairwise2
from scipy.spatial import cKDTree
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors
import json
d=MMCIF2Dict('6JP5.cif')
print('source',d.get('_entity_src_gen.pdbx_gene_src_scientific_name'),'resolution',d.get('_em_3d_reconstruction.resolution'))
print('ligand',[(i,n,f) for i,n,f in zip(d['_chem_comp.id'],d['_chem_comp.name'],d['_chem_comp.formula']) if i=='C5U'])
m=MMCIFParser(QUIET=True).get_structure('s','6JP5.cif')[0]
lig=[a for r in m.get_residues() if r.resname=='C5U' for a in r if a.element!='H']
prot=[a for a in m['A'].get_atoms() if a.element!='H' and a.parent.id[0]==' ' ]
tree=cKDTree([a.coord for a in prot])
contacts={}
for a in lig:
 for idx in tree.query_ball_point(a.coord,4.0):
  b=prot[idx]; r=b.parent; k=(r.resname,r.id[1]); dist=float(a-b)
  contacts[k]=min(contacts.get(k,100),dist)
print('heavy atoms',len(lig),'chain A',len(prot),'contacts <=4A',sorted((k,round(v,2)) for k,v in contacts.items()))
seq=''.join(d['_entity_poly.pdbx_seq_one_letter_code'][0].split())
for f in ['humanS.fa','humanC.fa']:
 h=str(SeqIO.read(f,'fasta').seq)
 from Bio.Align import PairwiseAligner
 align=PairwiseAligner(); align.match_score=2; align.mismatch_score=-1; align.open_gap_score=-10; align.extend_gap_score=-0.5
 al=align.align(seq,h)[0]
 print(f,'score',al.score,'aligned blocks',len(al.aligned[0]))
 mapping={i+1:j+1 for (s,e),(t,u) in zip(*al.aligned) for i,j in zip(range(s,e),range(t,u))}
 print('sequence pocket mapping (model numbering assumed sequence numbering)',[(k[0],k[1],h[mapping[k[1]]-1],mapping[k[1]]) for k in sorted(contacts) if k[1] in mapping])
