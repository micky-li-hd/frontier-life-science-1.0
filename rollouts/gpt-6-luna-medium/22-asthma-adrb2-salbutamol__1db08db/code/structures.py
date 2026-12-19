from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.Polypeptide import is_aa
import numpy as np
for code in ['7DHI','7DHR','6H7M','2Y04']:
 s=MMCIFParser(QUIET=True).get_structure(code,'data/raw/'+code+'.cif')
 print('\n',code)
 for c in s.get_chains():
  aa=[r for r in c if is_aa(r)]
  lig=[r for r in c if r.resname in ['68H','5FW']]
  print('chain',c.id,'aa',len(aa),'lig',[(r.resname,r.id[1]) for r in lig])
 ligs=[r for r in s.get_residues() if r.resname in ['68H','5FW']]
 for lig in ligs:
  la=[a for a in lig if a.element not in ['H','D']]
  atoms=[a for r in s.get_residues() if is_aa(r) for a in r if a.element not in ['H','D']]
  ns=NeighborSearch(atoms)
  contacts={}
  for a in la:
   for b in ns.search(a.coord,4):
    r=b.parent; key=(r.parent.id,r.resname,r.id[1])
    d=float(a-b)
    if key not in contacts or d<contacts[key]: contacts[key]=d
  print(lig.resname,'heavy atoms',len(la),'contacts <=4A',[(k,round(v,2)) for k,v in sorted(contacts.items())])
