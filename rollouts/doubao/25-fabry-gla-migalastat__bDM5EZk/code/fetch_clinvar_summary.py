import requests,json,time,os
from pathlib import Path
ids=json.load(open('analysis/data/clinvar_gla_ids.json'))
outdir=Path('analysis/data/clinvar_summaries'); outdir.mkdir(exist_ok=True)
S=requests.Session(); url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi'
for i in range(0,len(ids),200):
    batch=ids[i:i+200]; path=outdir/f'{i:05d}.json'
    if path.exists() and path.stat().st_size>1000: continue
    for attempt in range(5):
        r=S.get(url,params={'db':'clinvar','id':','.join(batch),'retmode':'json'},timeout=120)
        if r.ok and 'result' in r.text: break
        print('retry',i,r.status_code,r.text[:200],flush=True); time.sleep(2**attempt)
    r.raise_for_status(); x=r.json()
    if 'result' not in x: raise RuntimeError(r.text[:500])
    path.write_text(json.dumps(x))
    print(i+len(batch),len(x['result'])-1,flush=True)
    time.sleep(.36)
print('done')
