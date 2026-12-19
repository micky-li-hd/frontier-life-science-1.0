import requests,json,concurrent.futures
from pathlib import Path
p=Path('data/raw')
r=requests.get('https://rest.uniprot.org/uniprotkb/P17050.json'); print(r.status_code,r.json()['proteinDescription']['recommendedName']['fullName'])
q={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','operator':'exact_match','value':'P17050'}},'return_type':'entry'}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q); print(r.status_code,r.text[:1800]);(p/'naga_entries.json').write_text(r.text)
ids=[x['identifier'] for x in r.json()['result_set']]
def dl(i):
 try:
  r=requests.get(f'https://files.rcsb.org/download/{i}.pdb',timeout=40);r.raise_for_status();(p/(i+'.pdb')).write_bytes(r.content)
  print(i,[s.strip() for s in r.text.splitlines() if s.startswith(('REMARK   2 RESOLUTION','HETNAM'))][:8])
 except Exception as e:print(e)
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:list(ex.map(dl,ids[:30]))
