import requests,json,os,concurrent.futures
ents=json.load(open('analysis/out/rcsb_all_DGJ_entities.json'))['result_set']
pdbs=sorted({z['identifier'].split('_')[0] for z in ents})
os.makedirs('analysis/data/rcsb_polymer',exist_ok=True)
def inspect(p):
 ef=f'analysis/data/rcsb_entries/{p}.json'
 if not os.path.exists(ef):
  r=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{p}',timeout=60); r.raise_for_status(); open(ef,'w').write(r.text)
 e=json.load(open(ef)); out={'pdb':p,'title':e['struct'].get('title'),'resolution':e['rcsb_entry_info'].get('resolution_combined'),'polymers':[]}
 for n in e['rcsb_entry_container_identifiers'].get('polymer_entity_ids',[]):
  pf=f'analysis/data/rcsb_polymer/{p}_{n}.json'
  if not os.path.exists(pf):
   r=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{p}/{n}',timeout=60); r.raise_for_status(); open(pf,'w').write(r.text)
  x=json.load(open(pf)); ids=x.get('rcsb_polymer_entity_container_identifiers',{})
  refs=ids.get('reference_sequence_identifiers',[]) or []
  out['polymers'].append({'entity':n,'description':x.get('rcsb_polymer_entity',{}).get('pdbx_description'),'uniprot':[r.get('database_accession') for r in refs if r.get('database_name')=='UniProt'],'organism':[o.get('scientific_name') for o in x.get('rcsb_entity_source_organism',[])]})
 return out
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex: rows=list(ex.map(inspect,pdbs))
json.dump(rows,open('analysis/out/dgj_entry_identity.json','w'),indent=2)
for x in rows:
 print('\n',x['pdb'],x['resolution'],x['title'])
 for p in x['polymers']: print('  ',p)
