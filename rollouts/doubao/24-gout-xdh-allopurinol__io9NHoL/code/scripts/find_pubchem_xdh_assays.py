import json,time,requests
from pathlib import Path
OUT=Path('/app/analysis/raw/pubchem'); OUT.mkdir(parents=True,exist_ok=True)
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(url,attempts=8):
 last=None
 for i in range(attempts):
  try:
   r=requests.get(url,timeout=120)
   if r.ok and len(r.content)>100: return r
   last=RuntimeError(f'HTTP {r.status_code} len {len(r.content)}')
  except Exception as e: last=e
  print('retry',i+1,repr(last),flush=True); time.sleep(2+i)
 raise last
search_url=base+'esearch.fcgi?db=pcassay&term=allopurinol%20AND%20xanthine%20oxidase&retmax=5000&retmode=json'
r=get(search_url); search=r.json(); ids=search['esearchresult']['idlist']
(OUT/'search_allopurinol_xdh.json').write_text(json.dumps(search,indent=2))
print('count',search['esearchresult']['count'],'ids',len(ids),flush=True)
allrec={}
for start in range(0,len(ids),150):
 batch=ids[start:start+150]
 u=base+'esummary.fcgi?db=pcassay&retmode=json&id='+','.join(batch)
 r=get(u); j=r.json(); rec=j.get('result',{})
 (OUT/f'esummary_{start}.json').write_text(json.dumps(j))
 for aid in batch:
  if aid in rec: allrec[aid]=rec[aid]
 print('summaries',len(allrec),flush=True)
 time.sleep(0.45)
(OUT/'esummary_all.json').write_text(json.dumps(allrec,indent=2))
candidates=[]
for aid,x in allrec.items():
 targets=' '.join(t.get('name','')+' '+t.get('genesymbol','') for t in x.get('proteintargetlist',[]))
 if 'xanthine' in targets.lower():
  candidates.append({k:x.get(k) for k in ['aid','assayname','currentsourcename','sourcenamelist','assaysourceid','assaydescription','activityoutcomemethod','totalsidcount','activesidcount']})
print('xanthine-target assays',len(candidates))
for x in candidates:
 print(x['aid'],'|',x['currentsourcename'],'|',x['assayname'][:150],flush=True)
(OUT/'xanthine_target_candidates.json').write_text(json.dumps(candidates,indent=2))
