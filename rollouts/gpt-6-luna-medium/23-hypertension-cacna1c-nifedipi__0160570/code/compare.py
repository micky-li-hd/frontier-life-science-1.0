from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
from Bio import SeqIO,Align
import numpy as np
for file,lig in [('6JP5.cif','C5U'),('8WE8.cif','6UB')]:
 d=MMCIF2Dict(file); m=MMCIFParser(QUIET=True).get_structure('s',file)[0]
 print(file,'species',d.get('_entity_src_gen.pdbx_gene_src_scientific_name'),'resolution',d.get('_em_3d_reconstruction.resolution'))
 ls=[a for r in m.get_residues() if r.resname==lig for a in r if a.element!='H']
 ats=[a for a in m['A'].get_atoms() if a.element!='H' and a.parent.id[0]==' ']
 tree=cKDTree([a.coord for a in ats]); ct={}
 for a in ls:
  for j in tree.query_ball_point(a.coord,4):
   b=ats[j]; k=(b.parent.resname,b.parent.id[1]); ct[k]=min(ct.get(k,100),float(a-b))
 print('lig atoms',len(ls),'contacts',sorted((k,round(v,2)) for k,v in ct.items()))
