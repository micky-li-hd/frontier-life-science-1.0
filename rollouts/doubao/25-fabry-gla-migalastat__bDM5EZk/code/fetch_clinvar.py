import requests, json, time, gzip, os, re
from pathlib import Path
S=requests.Session(); base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
ids=json.load(open('analysis/data/clinvar_gla_ids.json'))
outdir=Path('analysis/data/clinvar_batches'); outdir.mkdir(exist_ok=True)
print('ids',len(ids))
for i in range(0,len(ids),100):
    batch=ids[i:i+100]
    path=outdir/f'{i:05d}.xml.gz'
    if path.exists() and path.stat().st_size>1000:
        continue
    for attempt in range(6):
        rr=S.get(base+'efetch.fcgi',params={'db':'clinvar','id':','.join(batch),'rettype':'vcv','retmode':'xml'},timeout=180)
        if rr.ok and '<VariationArchive' in rr.text: break
        print('retry',i,rr.status_code,len(rr.text),rr.text[:120],flush=True); time.sleep(2**attempt)
    rr.raise_for_status()
    if '<VariationArchive' not in rr.text:
        raise RuntimeError(f'no records at {i}: {rr.text[:500]}')
    with gzip.open(path,'wt',encoding='utf-8') as f: f.write(rr.text)
    print(i+len(batch),len(rr.text),flush=True)
    time.sleep(.36)
print('files',len(list(outdir.glob('*.xml.gz'))),'bytes',sum(p.stat().st_size for p in outdir.glob('*.gz')))
