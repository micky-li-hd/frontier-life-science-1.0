import requests,json,pathlib,time,concurrent.futures,collections
from rdkit import Chem
D=pathlib.Path('proof/raw'); P=D/'pdb'; P.mkdir(exist_ok=True)
ids=json.loads((D/'entries.json').read_text())
def fetch(id):
 p=P/(id+'.pdb')
 if not p.exists():
  r=requests.get('https://files.rcsb.org/download/'+id+'.pdb',timeout=60)
  if r.status_code!=200:return id,{}
  p.write_text(r.text)
 c=collections.Counter(l[17:20].strip() for l in p.read_text().splitlines() if l.startswith('HETATM'))
 return id,c
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex: results=dict(ex.map(fetch,ids))
counts=collections.Counter(k for c in results.values() for k in c)
print('PDB files',sum(bool(x) for x in results.values()),'unique hetero codes',len(counts))
target=Chem.MolFromSmiles(json.loads((D/'drug.json').read_text())['PropertyTable']['Properties'][0]['SMILES'])
matches=[]
for code,n in counts.items():
 if code in ['HOH','SO4','GOL','PO4','MG','NA','CL','K','EDO','PEG','ACT','DMS','CA','ZN','F','MPD','NAG','MES','TRS','FMT','EPE','BME','IPA','CIT','TAR','PGE','GOL']:continue
 p=D/('chem_'+code+'.json')
 if not p.exists():
  r=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/'+code,timeout=30)
  if r.status_code!=200:continue
  j=r.json(); p.write_text(json.dumps(j.get('rcsb_chem_comp_descriptor',{})))
 else:j={'rcsb_chem_comp_descriptor':json.loads(p.read_text())}
 desc=j.get('rcsb_chem_comp_descriptor',{})
 sm=desc.get('SMILES_stereo') or desc.get('SMILES')
 if sm:
  mol=Chem.MolFromSmiles(sm)
  if mol and Chem.MolToInchiKey(mol)==Chem.MolToInchiKey(target):
   hit=[id for id,c in results.items() if code in c]; matches.append((code,hit)); print('EXACT',code,hit)
(D/'matches.json').write_text(json.dumps(matches))
