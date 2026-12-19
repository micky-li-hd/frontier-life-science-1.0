from Bio.PDB import MMCIFParser,PDBParser,Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
import numpy as np
from pathlib import Path
p=Path('analysis/raw')
d=MMCIF2Dict(str(p/'8ZML.cif'))
print('resolution',d.get('_refine.ls_d_res_high'))
s=MMCIFParser(QUIET=True).get_structure('drug',str(p/'8ZML.cif'))[0]
t=PDBParser(QUIET=True).get_structure('atp',str(p/'7XZR.pdb'))[0]
for c in s:
 print('chain',c.id,'ligands',[(r.resname,r.id[1],len(r)) for r in c if r.resname in ['A1D8H','MG']])
ligs=[(c,r) for c in s for r in c if r.resname=='A1D8H']
for c,r in ligs:
 atoms=[a for a in r if a.element!='H']
 prot=[a for res in c if res.id[0]==' ' or res.resname=='TPO' for a in res if a.element!='H']
 dist=cdist([a.coord for a in atoms],[a.coord for a in prot])
 contacts={}
 for i,j in zip(*np.where(dist<4)):
  res=prot[j].parent; key=f'{res.resname}{res.id[1]}'
  contacts[key]=min(contacts.get(key,100),float(dist[i,j]))
 print('lig',c.id,len(atoms),'contacts <4 A',sorted((k,round(v,2)) for k,v in contacts.items()))
 print('polar pairs <=3.5 A',[(atoms[i].name,prot[j].parent.resname+str(prot[j].parent.id[1]),prot[j].name,round(dist[i,j],2)) for i,j in zip(*np.where(dist<=3.5)) if atoms[i].element in ['N','O'] and prot[j].element in ['N','O']])
 # align ATP analogue chain to drug chain by matching residue number and identity
 for tc in t:
  if not any(rr.resname=='ANP' for rr in tc): continue
  fixed=[]; moving=[]
  for res in c:
   if res.id[0]!=' ' or 'CA' not in res: continue
   rr=tc.child_dict.get(res.id)
   if rr is not None and rr.resname==res.resname and 'CA' in rr:
    fixed.append(res['CA']); moving.append(rr['CA'])
  sup=Superimposer(); sup.set_atoms(fixed,moving)
  rot,tran=sup.rotran
  anp=[a for rr in tc if rr.resname=='ANP' for a in rr if a.element!='H']
  dd=cdist([a.coord for a in atoms],np.array([a.coord for a in anp])@rot+tran)
  print('ANP chain',tc.id,'aligned CA',len(fixed),'RMSD',round(sup.rms,3),'min distance',round(dd.min(),3),'drug atoms within 2A ANP',int((dd.min(axis=1)<2).sum()))
