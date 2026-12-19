import requests,json,concurrent.futures
from pathlib import Path
p=Path('data/raw')
ids=[x['identifier'] for x in json.loads((p/'entries.json').read_text())['result_set']]
def dl(i):
 try:
  r=requests.get(f'https://files.rcsb.org/download/{i}.pdb',timeout=60); r.raise_for_status(); (p/(i+'.pdb')).write_bytes(r.content)
  lines=r.text.splitlines()
  print(i, [s.strip() for s in lines if s.startswith('HETNAM')][:12])
 except Exception as e: print(i,e)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex: list(ex.map(dl,ids))
r=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/property/IsomericSMILES,InChIKey/JSON',timeout=60);print('pubchem',r.status_code,r.text[:500]); 
if r.ok:(p/'drug.json').write_text(r.text)
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'clinvar','term':'GLA[gene] AND single_gene[properties]','retmax':10000,'retmode':'json'},timeout=60);print('clinvar search',r.status_code,r.text[:250],len(r.content)); 
if r.ok:(p/'clinids.json').write_text(r.text)
