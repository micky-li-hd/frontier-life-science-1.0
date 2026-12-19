from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import MMCIFParser
from scipy.spatial.distance import cdist
from rdkit import Chem
import numpy as np, requests
d=MMCIF2Dict('/app/analysis/8HEZ.cif')
print('entities',list(zip(d['_entity.id'],d['_entity.type'],d['_entity.pdbx_description'])))
print('chains',list(zip(d['_struct_asym.id'],d['_struct_asym.entity_id'])))
l=MMCIF2Dict(__import__('io').StringIO(requests.get('https://files.rcsb.org/ligands/download/LE6.cif').text))
for typ,prog,s in zip(l['_pdbx_chem_comp_descriptor.type'],l['_pdbx_chem_comp_descriptor.program'],l['_pdbx_chem_comp_descriptor.descriptor']):
 if typ=='SMILES_CANONICAL':
  print('ligand key',Chem.MolToInchiKey(Chem.MolFromSmiles(s)))
print('pubchem',requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/dapagliflozin/property/InChIKey/JSON').json())
m=MMCIFParser(QUIET=True).get_structure('s','/app/analysis/8HEZ.cif')
for c in m.get_chains():
 print('chain',c.id,'protein residues',sum(r.id[0]==' ' for r in c),'ligands',[(r.resname,r.id[1]) for r in c if r.resname=='LE6'])
lig=[a for a in m.get_atoms() if a.get_parent().resname=='LE6' and a.element!='H']
for c in m.get_chains():
 prot=[a for r in c if r.id[0]==' ' for a in r if a.element!='H']
 if not prot or not lig: continue
 dist=cdist([a.coord for a in lig],[a.coord for a in prot])
 print('chain',c.id,'min',dist.min())
 res={}
 for i,j in zip(*np.where(dist<4.0)):
  a=prot[j]; r=a.get_parent(); key=(r.id[1],r.resname)
  res[key]=min(res.get(key,99),dist[i,j])
 print('contacts',sorted((n,aa,round(v,2)) for (n,aa),v in res.items()))
 print('polar <=3.5',[(lig[i].name,prot[j].get_parent().resname,prot[j].get_parent().id[1],prot[j].name,round(dist[i,j],2)) for i,j in zip(*np.where(dist<3.5)) if lig[i].element in ['O','N'] and prot[j].element in ['O','N']])
