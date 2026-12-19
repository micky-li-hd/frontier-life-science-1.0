import requests,os
D='/app/data/raw/'
def get(url,name):
 r=requests.get(url,timeout=120); print(name,r.status_code,len(r.content),flush=True)
 if r.ok: open(D+name,'wb').write(r.content)
 return r
get('https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz','gtex.gct.gz')
get('https://rest.uniprot.org/uniprotkb/P53396.json','uniprot.json')
get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/bempedoic%20acid/SDF','drug.sdf')
q={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"P53396"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100}}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60); print('rcsb',r.status_code,r.text[:4000]); open(D+'pdbids.json','w').write(r.text)
