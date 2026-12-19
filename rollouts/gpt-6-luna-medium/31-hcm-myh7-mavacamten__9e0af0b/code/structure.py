import requests,os,collections,io
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from scipy.spatial.distance import cdist
import numpy as np
def fetch(url,path):
 if not os.path.exists(path):
  r=requests.get(url,timeout=90);r.raise_for_status();open(path,'wb').write(r.content)
 return path
sdf=fetch('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mavacamten/SDF','/app/analysis/mavacamten.sdf')
drug=Chem.SDMolSupplier(sdf)[0]; print('drug',Chem.MolToSmiles(drug),drug.GetNumHeavyAtoms())
for pdb in ['9GZ1','9GZ2','9YP9','9YR7','8QYQ','8QYR']:
 path=fetch('https://files.rcsb.org/download/'+pdb+'.cif','/app/analysis/'+pdb+'.cif')
 d=MMCIF2Dict(path)
 ids=d.get('_pdbx_nonpoly_scheme.mon_id',[])
 print('\n',pdb,'nonpoly',collections.Counter(ids))
 for cid in sorted(set(ids)):
  if cid in ['HOH','MG','ADP','ATP','PO4','CL','NA','K','GOL','SO4','CA','ZN','BEF']:continue
  try:
   f=fetch('https://files.rcsb.org/ligands/download/'+cid+'_ideal.sdf','/app/analysis/'+cid+'.sdf')
   mol=Chem.SDMolSupplier(f)[0]
   print('ligand',cid,Chem.MolToSmiles(mol), 'same',Chem.MolToSmiles(mol)==Chem.MolToSmiles(drug))
  except Exception as e: print('lig error',cid,str(e)[:100])
