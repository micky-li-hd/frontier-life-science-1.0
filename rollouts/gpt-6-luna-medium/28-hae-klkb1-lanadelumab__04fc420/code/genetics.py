import requests,time,json,collections,re
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
s=requests.Session()
def get(endpoint,**params):
 for attempt in range(8):
  time.sleep(0.45 if attempt==0 else 3)
  r=s.get(base+endpoint,params=params,timeout=50)
  if r.status_code==429 or r.status_code>=500:continue
  r.raise_for_status();return r.json()
 raise RuntimeError('rate limit')
out={}
for gene in ['KLKB1','SERPING1','F12','KNG1']:
 ids=get('esearch.fcgi',db='clinvar',term=gene+'[gene]',retmax=10000,retmode='json')['esearchresult']['idlist']
 rows=[]
 for start in range(0,len(ids),100):
  result=get('esummary.fcgi',db='clinvar',id=','.join(ids[start:start+100]),retmode='json')['result']
  for uid in result['uids']:
   v=result[uid]
   traits=[x.get('trait_name','') for x in v.get('germline_classification',{}).get('trait_set',[])]
   rows.append({'id':uid,'title':v.get('title'),'traits':traits,'consequence':v.get('molecular_consequence_list',[])})
 out[gene]=rows
 counts=collections.Counter(t for row in rows for t in row['traits'])
 hae=[r for r in rows if any('angioedema' in t.lower() for t in r['traits'])]
 print(gene,len(rows),'angioedema-labelled',len(hae),'labels',counts.most_common(5),flush=True)
 with open('analysis/tables/genetics.json','w') as f:json.dump(out,f)
