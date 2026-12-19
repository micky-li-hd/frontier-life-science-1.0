import requests,json,time
ids=json.load(open('analysis/data/clinvar_gla_ids.json'))[2200:]
for j in range(0,len(ids),40):
 b=ids[j:j+40]; path=f'analysis/data/clinvar_summaries/2200_{j:03d}.json'
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'clinvar','id':','.join(b),'retmode':'json'},timeout=120)
 print(j,r.status_code,len(r.text),flush=True); r.raise_for_status(); x=r.json()
 if 'result' not in x: raise RuntimeError(r.text[:500])
 open(path,'w').write(json.dumps(x)); time.sleep(.4)
