import requests,json,concurrent.futures
s=requests.Session()
q={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','operator':'exact_match','value':'P29597'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
j=s.get('https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps(q)}).json()
def fetch(p):
 try:
  e=requests.get('https://data.rcsb.org/rest/v1/core/entry/'+p,timeout=25).json()
  ids=e.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[])
  out=[]
  for i in ids:
   n=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{p}/{i}',timeout=25).json()
   c=n.get('pdbx_entity_nonpoly',{}).get('comp_id')
   if c:
    d=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/'+c,timeout=25).json()
    out.append((c,d.get('rcsb_chem_comp_descriptor',{}).get('InChIKey'),d.get('chem_comp',{}).get('name')))
  return p,out
 except Exception as e: return p,str(e)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 results=list(ex.map(fetch,[x['identifier'] for x in j['result_set']]))
json.dump(results,open('/app/analysis/tables/structures.json','w'),indent=2)
for p,ls in results:
 if 'BZZKEPGENYLQSC' in str(ls): print(p,ls)
print('entries',len(results),'errors',sum(isinstance(x[1],str) for x in results))
