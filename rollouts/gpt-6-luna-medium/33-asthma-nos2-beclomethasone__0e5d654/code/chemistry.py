import requests,json,io
from rdkit import Chem,DataStructs,rdBase
from rdkit.Chem import AllChem,Descriptors,rdFingerprintGenerator
S=requests.Session()
def fetch(u):
 r=S.get(u,timeout=35);r.raise_for_status();return r
j=fetch('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/20469,21700/property/IsomericSMILES,MolecularFormula/JSON').json()
json.dump(j,open('analysis/drugs.json','w'))
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
drugs={}
for x in j['PropertyTable']['Properties']:
 m=Chem.MolFromSmiles(x['SMILES']);drugs[x['CID']]=m
 print('drug',x['CID'],Chem.MolToSmiles(m),m.GetNumHeavyAtoms(),round(Descriptors.MolWt(m),2))
for lig in ['ITU','AT2','S71']:
 try:
  data=fetch('https://files.rcsb.org/ligands/download/'+lig+'_ideal.sdf').content
  open('analysis/'+lig+'.sdf','wb').write(data)
  m=Chem.MolFromMolBlock(data.decode())
  print('ligand',lig,m.GetNumHeavyAtoms(),[(cid,round(DataStructs.TanimotoSimilarity(gen.GetFingerprint(m),gen.GetFingerprint(d)),4)) for cid,d in drugs.items()])
 except Exception as e:print(lig,e)
for p in ['1NSI','2NSI','3E7G','3EJ8','3HR4','4CX7','4NOS','5XN3','6JWM','6JWN','6KEY']:
 try:
  e=fetch('https://data.rcsb.org/rest/v1/core/entry/'+p).json()
  ids=e['rcsb_entry_container_identifiers'].get('polymer_entity_ids',[])
  out=[]
  for n in ids:
   v=fetch(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{p}/{n}').json()
   out.append((n,[a.get('ncbi_scientific_name') for a in v.get('rcsb_entity_source_organism',[])],v.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids',[])))
  print(p,out)
 except Exception as e:print(p,e)
