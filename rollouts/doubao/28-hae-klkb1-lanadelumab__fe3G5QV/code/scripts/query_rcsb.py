import json, requests
ids=json.load(open('data/raw/rcsb/klkb1_entries.json'))['result_set']
ids=[x['identifier'] for x in ids]
q='''query($ids:[String!]!){ entries(entry_ids:$ids){ rcsb_id struct { title } rcsb_entry_info { resolution_combined } polymer_entities { rcsb_id rcsb_polymer_entity { pdbx_description } rcsb_polymer_entity_container_identifiers { auth_asym_ids entity_id } entity_poly { pdbx_seq_one_letter_code_can pdbx_strand_id } } } }'''
r=requests.post('https://data.rcsb.org/graphql',json={'query':q,'variables':{'ids':ids}},timeout=120)
print(r.status_code, len(r.content))
print(r.text[:500])
r.raise_for_status()
open('data/raw/rcsb/klkb1_polymer_metadata.json','w').write(json.dumps(r.json(),indent=2))
for e in r.json()['data']['entries']:
    print('\n',e['rcsb_id'],e.get('rcsb_entry_info',{}).get('resolution_combined'))
    for pe in e['polymer_entities']:
        desc=pe.get('rcsb_polymer_entity',{}).get('pdbx_description')
        seq=pe.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can','') or ''
        print(' ',pe['rcsb_id'],desc,'len',len(seq),seq[:35])
