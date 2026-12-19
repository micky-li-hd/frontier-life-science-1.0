import requests
s=requests.Session(); s.headers['User-Agent']='Mozilla/5.0 research-analysis'
queries={
 'rcsb_dupilumab': {'query':{'type':'terminal','service':'full_text','parameters':{'value':'dupilumab'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':50}}},
 'rcsb_il4r': {'query':{'type':'terminal','service':'full_text','parameters':{'value':'interleukin-4 receptor alpha'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
}
for name,q in queries.items():
 try:
  r=s.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=30)
  print('\n',name,r.status_code)
  print(r.text[:15000])
  open(f'/app/analysis/results/{name}.json','w').write(r.text)
 except Exception as e: print(name,repr(e))
try:
 r=s.get('https://rest.ensembl.org/lookup/symbol/homo_sapiens/IL4R?content-type=application/json',timeout=30)
 print('\nensembl_il4r',r.status_code,r.text[:5000]); open('/app/analysis/results/ensembl_il4r.json','w').write(r.text)
except Exception as e: print('ensembl',repr(e))
