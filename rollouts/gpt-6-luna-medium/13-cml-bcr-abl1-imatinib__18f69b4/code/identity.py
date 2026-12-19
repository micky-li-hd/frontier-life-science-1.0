from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
import re
text=open('/app/data/raw/STI.cif').read()
line=next(l for l in text.splitlines() if l.startswith('STI  SMILES_CANONICAL  CACTVS'))
s=re.search(r'"([^"]+)"',line).group(1)
a=Chem.MolFromSmiles(s)
b=next(iter(Chem.SDMolSupplier('/app/data/raw/imatinib.sdf')))
print('CCD',rdMolDescriptors.CalcMolFormula(a),'PubChem',rdMolDescriptors.CalcMolFormula(b),'canonical equal',Chem.MolToSmiles(a)==Chem.MolToSmiles(b),'heavy atoms',a.GetNumHeavyAtoms(),b.GetNumHeavyAtoms())
