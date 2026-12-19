import json
from rdkit import Chem
from rdkit.Chem import Descriptors,rdMolDescriptors
p=json.load(open('data/raw/cvl218_properties.json'))['PropertyTable']['Properties']
for r in p:
 m=Chem.MolFromSmiles(r['ConnectivitySMILES'])
 fr=Chem.GetMolFrags(m,asMols=True)
 main=max(fr,key=lambda t:t.GetNumHeavyAtoms())
 print(r['CID'], 'fragments',len(fr),'formula',rdMolDescriptors.CalcMolFormula(m),'mass',round(Descriptors.MolWt(m),2),'parent',Chem.MolToSmiles(main))
