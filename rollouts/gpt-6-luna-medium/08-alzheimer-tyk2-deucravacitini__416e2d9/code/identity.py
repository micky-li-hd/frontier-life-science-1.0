from rdkit import Chem
import requests
a=Chem.SDMolSupplier('/app/data/raw/drug.sdf')[0]
j=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/LB7',timeout=25).json()
b=Chem.MolFromSmiles(j['rcsb_chem_comp_descriptor']['SMILES'])
print('drug isotopes',[(x.GetSymbol(),x.GetIsotope()) for x in a.GetAtoms() if x.GetIsotope()])
print('CCD isotopes',[(x.GetSymbol(),x.GetIsotope()) for x in b.GetAtoms() if x.GetIsotope()])
def strip(m):
 m=Chem.Mol(m)
 for a in m.GetAtoms(): a.SetIsotope(0)
 return Chem.MolToSmiles(Chem.RemoveHs(m))
print('equal after isotope removal',strip(a)==strip(b))
print(strip(a));print(strip(b))
