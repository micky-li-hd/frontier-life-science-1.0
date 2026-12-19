from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
import numpy as np
s=PDBParser(QUIET=True).get_structure('s','/app/data/raw/pdb/6NZP.pdb')
for chain in s[0]:
 lig=[a for r in chain if r.resname=='LB7' for a in r if a.element!='H']
 prot=[a for r in chain if r.id[0]==' ' for a in r if a.element!='H']
 if not lig:continue
 d=cdist([a.coord for a in lig],[a.coord for a in prot])
 hits={}
 for j,a in enumerate(prot):
  res=a.parent; key=(res.resname,res.id[1]); hits[key]=min(hits.get(key,999),float(d[:,j].min()))
 print('chain',chain.id,'ligand atoms',len(lig),'protein atoms',len(prot),'minimum',round(float(d.min()),2))
 print('residues <= 4 A',[(k,round(v,2)) for k,v in sorted(hits.items(),key=lambda kv:kv[0][1]) if v<=4])
 for i,j in zip(*np.where(d<=3.5)):
  if lig[i].element in ['N','O'] and prot[j].element in ['N','O']:
   print('polar pair',lig[i].name,prot[j].parent.resname,prot[j].parent.id[1],prot[j].name,round(float(d[i,j]),2))
