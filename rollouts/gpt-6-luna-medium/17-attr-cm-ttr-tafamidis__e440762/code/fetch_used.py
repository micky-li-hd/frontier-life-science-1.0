import pathlib,requests
p=pathlib.Path('/app/data/raw');p.mkdir(parents=True,exist_ok=True)
urls={i+'.cif':'https://files.rcsb.org/download/'+i+'.cif' for i in ['3TCT','1F41','1TTA','1TTC','1TTR','8G9R','8GBR','8E7D','6SDZ']}
urls.update({'3MI.cif':'https://files.rcsb.org/ligands/download/3MI.cif','TTR.json':'https://rest.uniprot.org/uniprotkb/P02766.json','tafamidis.json':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/tafamidis/property/CanonicalSMILES/JSON','3tct.ccp4':'https://www.ebi.ac.uk/pdbe/entry-files/download/3tct.ccp4','3tct_diff.ccp4':'https://www.ebi.ac.uk/pdbe/entry-files/download/3tct_diff.ccp4'})
for name,url in urls.items():
 if (p/name).exists():
  print(name,'cached');continue
 r=requests.get(url,timeout=90);r.raise_for_status();(p/name).write_bytes(r.content);print(name,len(r.content))
