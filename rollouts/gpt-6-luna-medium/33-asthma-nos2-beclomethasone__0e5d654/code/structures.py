import requests,json,concurrent.futures
j=json.load(open('analysis/NOS2.json'))
ids=[x['id'] for x in j['uniProtKBCrossReferences'] if x['database']=='PDB']
def get(i):
 try:
  r=requests.get('https://data.rcsb.org/rest/v1/core/entry/'+i,timeout=25);r.raise_for_status(); e=r.json()
  c=e['rcsb_entry_container_identifiers']; lig=[]
  for n in c.get('non_polymer_entity_ids',[]):
   q=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{i}/{n}',timeout=25);q.raise_for_status()
   x=q.json()['pdbx_entity_nonpoly'];lig.append((x.get('comp_id'),x.get('name')))
  org=e.get('rcsb_entry_info',{}).get('source_organism_count')
  return (i,org,lig)
 except Exception as ex:return (i,str(ex))
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex: out=list(ex.map(get,ids))
for x in out:print(x)
json.dump(out,open('analysis/structures.json','w'))
