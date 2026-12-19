from Bio.PDB import MMCIFParser
from scipy.spatial.distance import cdist
import numpy as np
for pdb in ['9GZ1','9GZ2','9YP9','9YR7']:
 model=MMCIFParser(QUIET=True).get_structure(pdb,'/app/analysis/'+pdb+'.cif')[0]
 prot=[(c.id,r,a) for c in model for r in c if r.id[0]==' ' for a in r if a.element!='H']
 lig=[(c.id,r,a) for c in model for r in c if r.resname=='XB2' for a in r if a.element!='H']
 print(pdb,'protein chains',sorted(set(c for c,r,a in prot)),'ligands',sorted(set((c,r.id[1]) for c,r,a in lig)))
 for lc,li in sorted(set((c,r.id[1]) for c,r,a in lig)):
  la=[a for c,r,a in lig if c==lc and r.id[1]==li]
  distances=cdist([a.coord for a in la],[a.coord for c,r,a in prot])
  ix=np.where(distances.min(axis=0)<4)[0]
  res=sorted(set((prot[i][0],prot[i][1].id[1],prot[i][1].resname) for i in ix))
  print('lig',lc,li,'min',round(distances.min(),2),'contacts <4A',res)
