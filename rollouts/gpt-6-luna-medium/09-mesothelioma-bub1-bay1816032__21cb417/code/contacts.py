from Bio.PDB import MMCIFParser, MMCIF2Dict
from scipy.spatial.distance import cdist
import numpy as np
p='/app/data/raw/6f7b.cif'
d=MMCIF2Dict.MMCIF2Dict(p)
for k in ['_exptl.method','_refine.ls_d_res_high','_refine.ls_R_factor_R_free','_struct_ref.pdbx_db_accession','_struct_ref_seq.db_align_beg','_struct_ref_seq.db_align_end']:
 print(k,d.get(k))
s=MMCIFParser(QUIET=True).get_structure('6F7B',p)[0]
lig=[(c,r,a) for c in s for r in c if r.resname=='CVQ' for a in r if a.element!='H']
prot=[(c,r,a) for c in s for r in c for a in r if r.id[0]==' ' and a.element!='H']
print('ligand chains',[(c.id,r.id) for c,r,a in lig[:1]],'heavy atoms',len(lig),'protein atoms',len(prot))
dist=cdist([a.coord for c,r,a in lig],[a.coord for c,r,a in prot])
for i,j in zip(*np.where(dist<3.5)):
 c,r,a=prot[j]; l=lig[i][2]
 if a.element in ('N','O') and l.element in ('N','O'):
  print('polar proximity',c.id,r.resname,r.id[1],a.name,l.name,round(dist[i,j],2))
res={}
for j,(c,r,a) in enumerate(prot):
 if dist[:,j].min()<4:
  key=(c.id,r.resname,r.id[1]);res[key]=min(res.get(key,999),float(dist[:,j].min()))
print('residues within 4 A',sorted((k,round(v,2)) for k,v in res.items()))
