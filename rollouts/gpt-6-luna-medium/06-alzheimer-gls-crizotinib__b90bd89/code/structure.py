import requests,concurrent.futures,json
q={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','operator':'exact_match','value':'O94925'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=30).json()
ids=[x['identifier'] for x in r['result_set']]
def get(i):
 try:
  r=requests.get('https://data.rcsb.org/rest/v1/core/entry/'+i,timeout=25);r.raise_for_status(); j=r.json()
  info=j.get('rcsb_entry_info',{})
  return i,info.get('nonpolymer_bound_components',[]),info.get('resolution_combined',[]),j.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[])
 except Exception as e:return i,[],[],[str(e)]
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex: out=list(ex.map(get,ids))
for row in out: print(*row)
json.dump(out,open('analysis/tables/gls_pdb.json','w'))
