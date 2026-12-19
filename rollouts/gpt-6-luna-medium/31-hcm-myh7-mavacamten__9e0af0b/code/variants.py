import requests,time,json,collections,os
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(endpoint,params):
 for i in range(5):
  try:
   time.sleep(.4); r=requests.get(base+endpoint,params=params,timeout=60);r.raise_for_status();return r.json()
  except Exception as e: print('retry',str(e)[:100],flush=True);time.sleep(2)
 raise RuntimeError('failed')
queries={'HCM':'MYH7[gene] AND "hypertrophic cardiomyopathy"[disease]', 'DCM':'MYH7[gene] AND "dilated cardiomyopathy"[disease]', 'all':'MYH7[gene]'}
for label,q in queries.items():
 j=get('esearch.fcgi',dict(db='clinvar',term=q,retmode='json',retmax=10000))['esearchresult']
 ids=j['idlist'];print(label,'total',j['count'],'retrieved IDs',len(ids),flush=True)
 data=[]
 for k in range(0,len(ids),200):
  out=get('esummary.fcgi',dict(db='clinvar',id=','.join(ids[k:k+200]),retmode='json'))['result']
  data.extend(out[x] for x in out['uids'])
 json.dump(data,open('/app/analysis/'+label+'.json','w'))
 print(label,'classification',collections.Counter(x.get('germline_classification',{}).get('description','missing') for x in data),flush=True)
 print('sample',str(data[0])[:1200],flush=True)
