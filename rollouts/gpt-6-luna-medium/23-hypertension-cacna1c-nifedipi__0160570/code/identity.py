from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Chem import inchi
import json
d=MMCIF2Dict('C5U.cif')
print('descriptor types',d.get('_pdbx_chem_comp_descriptor.type'))
sm=d['_pdbx_chem_comp_descriptor.descriptor']
for s in sm:
 try:
  m=Chem.MolFromSmiles(s)
  if m:
   key=inchi.MolToInchiKey(m)
   if key: print('descriptor key',key); break
 except Exception: pass
j=json.load(open('nif.json'))['PropertyTable']['Properties'][0]
print('PubChem key',j['InChIKey'],'match',key==j['InChIKey'])
