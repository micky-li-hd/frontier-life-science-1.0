import requests,json,concurrent.futures
ids=[r[0] for r in json.load(open('analysis/tables/gls_pdb.json'))]
def get(path):
 for _ in range(3):
  try:
   r=requests.get('https://data.rcsb.org/rest/v1/core/'+path,timeout=20);r.raise_for_status();return r.json()
  except Exception:pass
 return {}
def entry(i):
 j=get('entry/'+i); out=[]
 for n in j.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]):
  p=get('nonpolymer_entity/'+i+'/'+n)
  c=p.get('pdbx_entity_nonpoly',{}).get('comp_id')
  if c:out.append(c)
 return i,out
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex: pairs=dict(ex.map(entry,ids))
cs=set(c for v in pairs.values() for c in v)
def comp(c):
 j=get('chemcomp/'+c);return c,j.get('rcsb_chem_comp_descriptor',{}).get('InChIKey')
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex: keys=dict(ex.map(comp,cs))
print('entries',len(pairs),'components',len(cs),'unresolved',sum(v is None for v in keys.values()))
print('components',keys)
print('crizotinib matches',[(i,c) for i,cc in pairs.items() for c in cc if keys.get(c)=='KTEIFNKAUNYNJU-GFCCVEGCSA-N'])
json.dump({'entries':pairs,'keys':keys},open('analysis/tables/ligands.json','w'))
