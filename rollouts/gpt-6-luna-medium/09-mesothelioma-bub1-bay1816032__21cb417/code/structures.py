import requests,json,concurrent.futures,os
ids=[x['identifier'] for x in json.load(open('/app/analysis/pdbids.json'))['result_set']]
def get(u):
 r=requests.get(u,timeout=20); r.raise_for_status(); return r.json()
def run(i):
 try:
  j=get('https://data.rcsb.org/rest/v1/core/entry/'+i)
  ns=j.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[])
  out=[]
  for n in ns:
   k=get('https://data.rcsb.org/rest/v1/core/nonpolymer_entity/'+i+'/'+n)
   c=k.get('pdbx_entity_nonpoly',{}); out.append(c)
  print(i,out,flush=True)
 except Exception as e: print(i,str(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex: list(ex.map(run,ids))
