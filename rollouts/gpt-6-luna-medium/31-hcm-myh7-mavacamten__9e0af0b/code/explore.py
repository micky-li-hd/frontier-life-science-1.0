import requests,json
s=requests.Session()
q={"query":{"type":"terminal","service":"text","parameters":{"attribute":"chem_comp.name","operator":"contains_words","value":"mavacamten"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100}}}
r=s.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60); print(r.status_code,r.text[:5000])
u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi'
r=s.get(u,params={'db':'clinvar','term':'MYH7[gene] AND "hypertrophic cardiomyopathy"[disease]','retmode':'json','retmax':5},timeout=60);print(r.status_code,r.text[:1000])
