from Bio.PDB import MMCIFParser
from scipy.spatial.distance import cdist
import numpy as np,pandas as pd
s=MMCIFParser(QUIET=True).get_structure('9MGL','data/raw/9MGL.cif')
model=s[0]
for chain in model:
 print('chain',chain.id,'residues',len(chain), 'nonpoly',[(r.resname,r.id[1]) for r in chain if r.id[0]!=' ' and r.resname!='HOH'][:15])
lig=[r for c in model for r in c if r.resname=='A1BLM']
print('ligands',len(lig))
for l in lig:
 la=[a for a in l if a.element!='H']; xyz=np.array([a.coord for a in la])
 prot=[a for c in model for r in c if r.id[0]==' ' for a in r if a.element!='H']
 d=cdist(xyz,np.array([a.coord for a in prot]))
 near={}
 pairs=[]
 for i,j in zip(*np.where(d<4.0)):
  a=prot[j]; r=a.parent; k=(r.parent.id,r.resname,r.id[1])
  near[k]=min(near.get(k,999),d[i,j])
  if la[i].element in ['N','O'] and a.element in ['N','O'] and d[i,j]<3.5:
   pairs.append((la[i].name,k,a.name,round(d[i,j],2)))
 print('lig chain',l.parent.id,'atoms',len(la),'occupancy',np.mean([a.occupancy for a in la]),'B',np.mean([a.bfactor for a in la]))
 print('contacts <4A',sorted([(k,round(v,2)) for k,v in near.items()],key=lambda x:x[1]))
 print('N/O pairs <3.5A',pairs)
 mta=[a for c in model for r in c if r.resname=='MTA' for a in r if a.element!='H']
 if mta: print('MTA minimum distance',round(cdist(xyz,np.array([a.coord for a in mta])).min(),2))
