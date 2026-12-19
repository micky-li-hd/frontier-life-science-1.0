from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
m=MMCIFParser(QUIET=True).get_structure('complex','data/raw/1n8z.cif')[0]
print('chains',[(c.id,len(list(c.get_residues()))) for c in m])
def atoms(c): return [a for r in m[c] if r.id[0]==' ' for a in r if a.element!='H']
target=atoms('C'); ns=NeighborSearch(target)
pairs=[]
for c in ['A','B']:
 for a in atoms(c):
  for b in ns.search(a.coord,5):
   pairs.append((c,a.parent.id[1],a.parent.resname,b.parent.id[1],b.parent.resname,float(a-b),a.element,b.element))
for cutoff in [3,4,5]:
 q=[p for p in pairs if p[5]<=cutoff]
 print(cutoff,'atom pairs',len(q),'antibody residues',len(set((p[0],p[1]) for p in q)),'HER2 residues',len(set(p[3] for p in q)))
print('polar candidate <=3.5',len([p for p in pairs if p[5]<=3.5 and p[6] in 'NO' and p[7] in 'NO']))
print('HER2 contact residues',sorted(set((p[3],p[4]) for p in pairs if p[5]<=4)))
import pandas as pd
pd.DataFrame(pairs,columns=['chain','ab_res','ab_name','her2_res','her2_name','distance','element1','element2']).to_csv('analysis/tables/interface.csv',index=False)
