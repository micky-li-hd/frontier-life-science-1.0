import requests, pathlib
p=pathlib.Path('/app/data/raw');p.mkdir(exist_ok=True,parents=True)
urls={**{f'{i}.cif':f'https://files.rcsb.org/download/{i}.cif' for i in ['3TCT','1TTA','1F41','2ROX','4TLT']},'TTR.fasta':'https://rest.uniprot.org/uniprotkb/P02766.fasta','tafamidis.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/tafamidis/property/CanonicalSMILES/JSON'}
for n,u in urls.items():
 try:
  r=requests.get(u,timeout=45);r.raise_for_status();(p/n).write_bytes(r.content);print(n,len(r.content))
 except Exception as e: print(n,e)
