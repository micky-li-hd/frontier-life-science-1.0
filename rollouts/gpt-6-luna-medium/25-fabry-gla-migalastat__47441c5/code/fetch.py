import requests,json
from pathlib import Path
p=Path('data/raw')
def get(url,name):
 r=requests.get(url,timeout=60); print(name,r.status_code,len(r.content)); r.raise_for_status(); (p/name).write_bytes(r.content); return r
u=get('https://rest.uniprot.org/uniprotkb/P06280.json','gla.json').json()
print('sequence length',len(u['sequence']['value']))
q={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','operator':'exact_match','value':'P06280'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':1000}}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60); print('search',r.status_code,r.text[:3000]); 
if r.ok: (p/'entries.json').write_text(r.text)
