import requests
from Bio.PDB import MMCIFParser
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
p=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/BAY-1816032/property/CanonicalSMILES,InChIKey,MolecularFormula/JSON',timeout=20).json()['PropertyTable']['Properties'][0]
c=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/CVQ',timeout=20).json()['rcsb_chem_comp_descriptor']
m=Chem.MolFromSmiles(c['SMILES']); k=Chem.MolToInchiKey(m)
print('PubChem CID',p['CID'],'formula',p['MolecularFormula'],'key',p['InChIKey'])
print('PDB ligand formula',rdMolDescriptors.CalcMolFormula(m),'key',k,'identity match',k==p['InChIKey'])
s=MMCIFParser(QUIET=True).get_structure('s','/app/data/raw/6f7b.cif')[0]
lig=[a for r in s['A'] if r.resname=='CVQ' for a in r if a.element!='H']
print('ligand occupancy min median max',np.quantile([a.occupancy for a in lig],[0,.5,1]))
print('ligand B median',np.median([a.bfactor for a in lig]),'protein B median',np.median([a.bfactor for r in s['A'] if r.id[0]==' ' for a in r if a.element!='H']))
