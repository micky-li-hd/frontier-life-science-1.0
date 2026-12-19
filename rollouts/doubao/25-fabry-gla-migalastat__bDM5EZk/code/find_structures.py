import requests, json
url='https://search.rcsb.org/rcsbsearch/v2/query'
for attr in ['rcsb_polymer_entity_container_identifiers.uniprot_ids','rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession']:
    q={"query":{"type":"terminal","service":"text","parameters":{"attribute":attr,"operator":"exact_match","value":"P06280"}},"return_type":"polymer_entity","request_options":{"paginate":{"start":0,"rows":200},"results_content_type":["experimental"]}}
    r=requests.post(url,json=q,timeout=60)
    print(attr, r.status_code)
    if r.ok:
        x=r.json(); print('total',x.get('total_count'))
        json.dump(x,open(f'analysis/out/rcsb_entities_{attr.split(".")[-2]}.json','w'),indent=2)
        print([z['identifier'] for z in x.get('result_set',[])[:20]])
    else: print(r.text[:1000])
