import requests,pathlib
D=pathlib.Path('proof/raw'); D.mkdir(parents=True,exist_ok=True)
for name,url in [
 ('drug.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/59634741/property/CanonicalSMILES,IsomericSMILES,InChIKey,MolecularFormula/JSON'),
 ('sequence.txt','https://rest.uniprot.org/uniprotkb/P30613.fasta')]:
 r=requests.get(url,timeout=60);r.raise_for_status();(D/name).write_text(r.text)
 print(name,len(r.content))
