import requests,json,time,pathlib
D=pathlib.Path('proof/raw'); D.mkdir(exist_ok=True)
s=requests.Session()
def get(url,**kw):
 for i in range(5):
  r=s.get(url,timeout=60,**kw)
  if r.status_code==200:return r
  time.sleep(2+i)
 r.raise_for_status()
def save(name,obj): (D/name).write_text(json.dumps(obj))
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
j=get(base+'esearch.fcgi',params=dict(db='clinvar',term='PKLR[gene]',retmax=10000,retmode='json')).json()
ids=j['esearchresult']['idlist']; print('ClinVar IDs',len(ids))
records={}
for i in range(0,len(ids),100):
 time.sleep(.4)
 j=get(base+'esummary.fcgi',params=dict(db='clinvar',id=','.join(ids[i:i+100]),retmode='json')).json()['result']
 for k in j['uids']: records[k]={f:j[k].get(f) for f in ['title','genes','germline_classification','clinical_significance','variation_set','molecular_consequence_list']}
save('clinvar.json',records)
q={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"P30613"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":1000}}}
r=s.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60); print('RCSB',r.status_code,r.text[:250] if r.status_code!=200 else '')
if r.status_code==200:
 j=r.json(); entries=[x['identifier'] for x in j.get('result_set',[])]; save('entries.json',entries); print('entries',len(entries),entries)
