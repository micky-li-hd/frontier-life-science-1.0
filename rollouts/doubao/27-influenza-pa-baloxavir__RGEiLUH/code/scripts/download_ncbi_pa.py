#!/usr/bin/env python3
import json, time, requests, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'analysis/data/ncbi_pa'; OUT.mkdir(parents=True,exist_ok=True)
S=requests.Session()
BASE='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'

def get_retry(url, params=None, data=None, tries=6):
    for i in range(tries):
        try:
            r=S.get(url,params=params,timeout=180) if data is None else S.post(url,data=data,timeout=180)
            if r.status_code==200 and r.text:
                return r
            print('bad status',r.status_code,len(r.content),r.text[:100],flush=True)
        except Exception as e:
            print('retry exception',repr(e),flush=True)
        time.sleep(2*(i+1))
    raise RuntimeError('request failed')

for species,taxid in [('B',11520),('A',197911)]:
    q=f'txid{taxid}[Organism:exp] AND PA[Gene]'
    idfile=OUT/f'{species}_ids.json'
    if idfile.exists():
        ids=json.loads(idfile.read_text())['idlist']
    else:
        r=get_retry(BASE+'esearch.fcgi',params={'db':'protein','term':q,'retmax':300000,'retmode':'json'})
        d=r.json()['esearchresult']; ids=d['idlist']
        idfile.write_text(json.dumps({'query':q,'count':d['count'],'retrieved_ids':len(ids),'idlist':ids}))
        print(species,'count',d['count'],'ids',len(ids),flush=True)
    batchdir=OUT/species; batchdir.mkdir(exist_ok=True)
    step=500
    for start in range(0,len(ids),step):
        end=min(start+step,len(ids)); fp=batchdir/f'{start:07d}_{end:07d}.fasta'
        if fp.exists() and fp.stat().st_size>100:
            continue
        chunk=ids[start:end]
        r=get_retry(BASE+'efetch.fcgi',data={'db':'protein','id':','.join(chunk),'rettype':'fasta','retmode':'text'})
        if not r.text.startswith('>'):
            raise RuntimeError(f'unexpected efetch output {species} {start}: {r.text[:200]}')
        fp.write_text(r.text)
        if (start//step)%10==0 or end==len(ids):
            print(species,start,end,'bytes',len(r.content),flush=True)
        time.sleep(0.36)
    print('DONE',species,len(ids),flush=True)
