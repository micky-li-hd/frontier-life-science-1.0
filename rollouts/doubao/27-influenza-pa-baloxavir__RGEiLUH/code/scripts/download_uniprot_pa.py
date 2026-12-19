#!/usr/bin/env python3
import json, time, requests
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'analysis/data/uniprot_pa'
OUT.mkdir(parents=True,exist_ok=True)
query='(taxonomy_id:197911 OR taxonomy_id:11520) AND (gene:PA OR protein_name:"Polymerase acidic protein")'
url='https://rest.uniprot.org/uniprotkb/search'
params={'query':query,'format':'json','size':500}
all_results=[]; page=0; meta=[]
while True:
    r=requests.get(url,params=params,timeout=120)
    print('page',page,'status',r.status_code,'bytes',len(r.content),'total',r.headers.get('X-Total-Results'),flush=True)
    r.raise_for_status()
    (OUT/f'page_{page:03d}.json').write_bytes(r.content)
    d=r.json(); results=d.get('results',[])
    all_results.extend(results)
    meta.append({'page':page,'n':len(results),'total':r.headers.get('X-Total-Results'),
                 'release':r.headers.get('X-UniProt-Release'),'date':r.headers.get('X-UniProt-Release-Date')})
    nxt=r.links.get('next',{}).get('url')
    if not nxt: break
    url=nxt; params=None; page+=1
    time.sleep(0.4)
(OUT/'download_meta.json').write_text(json.dumps({'query':query,'pages':meta,'retrieved':len(all_results)},indent=2))
(OUT/'all_results.json').write_text(json.dumps(all_results))
print('retrieved',len(all_results))
