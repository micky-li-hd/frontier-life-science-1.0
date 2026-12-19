from Bio.PDB import PDBParser
import numpy as np
for id in ['6JXH','6JXK']:
 m=PDBParser(QUIET=True).get_structure(id,f'/app/analysis/{id}.pdb')[0]
 atoms=list(m.get_atoms())
 print(id)
 for a in atoms:
  if a.element!='K':continue
  near=sorted((float(a-b),b) for b in atoms if b.element=='O' and b.get_parent().id[0]==' ' and b.get_parent().get_parent().id==a.get_parent().get_parent().id)
  print('ion',a.get_parent().id[1],a.get_parent().get_parent().id,'nearest O',[(round(d,2),b.get_parent().resname,b.get_parent().id[1],b.name) for d,b in near[:6]])
