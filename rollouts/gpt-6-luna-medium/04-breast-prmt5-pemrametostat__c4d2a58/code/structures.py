import requests,concurrent.futures,json,pathlib
s=requests.Session()
q={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"O14744"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":200}}}
r=s.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q); ids=[x['identifier'] for x in r.json()['result_set']]
query='query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id nonpolymer_entities{nonpolymer_comp{chem_comp{id name} pdbx_chem_comp_descriptor{descriptor type}}}}}'
def get(batch):
 for attempt in range(3):
  try:
   r=requests.post('https://data.rcsb.org/graphql',json={'query':query,'variables':{'ids':batch}},timeout=35); r.raise_for_status(); return r.json()
  except Exception as e: err=e
 return {'error':str(err)}
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex: results=list(ex.map(get,[ids[i:i+15] for i in range(0,len(ids),15)]))
pathlib.Path('analysis/tables/rcsb_ligands.json').write_text(json.dumps(results))
for res in results:
 if 'data' not in res or not res['data']: print(str(res)[:500]); continue
 for e in res['data']['entries']:
  for n in e['nonpolymer_entities'] or []:
   c=n['nonpolymer_comp']; name=c['chem_comp']['name']
   if any(k in name.lower() for k in ['acetylpiperidin','tetrahydroisoquinolin','pemrametostat','gsk','epz']): print(e['rcsb_id'],c)
