import requests,time,json,re
from pathlib import Path
ROOT=Path('/app/analysis')
queries=[
 ('prmt5_rb1','PRMT5[All Fields] AND RB1[All Fields] AND gse[Filter]'),
 ('pemrametostat_breast','pemrametostat[All Fields] AND breast[All Fields] AND gse[Filter]'),
 ('gsk3326595_breast','GSK3326595[All Fields] AND breast[All Fields] AND gse[Filter]'),
 ('rbko_crispr_breast','RB1 knockout[All Fields] AND CRISPR[All Fields] AND breast[All Fields] AND gse[Filter]'),
 ('prmt5_viability_breast','PRMT5[All Fields] AND (viability[All Fields] OR proliferation[All Fields] OR growth[All Fields]) AND breast[All Fields] AND gse[Filter]'),
]
s=requests.Session(); s.headers['User-Agent']='Mozilla/5.0 (raw data search)'
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
allout={}
for name,q in queries:
    ids=[]
    for attempt in range(6):
        try:
            r=s.get(base+'esearch.fcgi',params={'db':'gds','term':q,'retmax':500,'retmode':'json'},timeout=45)
            r.raise_for_status(); j=r.json(); ids=j['esearchresult']['idlist']; break
        except Exception as e:
            print(name,'esearch retry',attempt,type(e).__name__,flush=True); time.sleep(1+attempt)
    print('\nQUERY',name,'ids',len(ids),flush=True)
    rows=[]
    for uid in ids:
        acc=''
        for attempt in range(4):
            try:
                r=s.get(base+'esummary.fcgi',params={'db':'gds','id':uid,'retmode':'json'},timeout=45)
                r.raise_for_status(); j=r.json()['result'][uid]; acc=j.get('accession',''); n=j.get('n_samples'); typ=j.get('gdstype',''); break
            except Exception:
                time.sleep(.8+attempt)
        rows.append((acc,n,typ)); print(acc,n,typ,flush=True)
        time.sleep(.36)
    allout[name]={'query':q,'rows':rows}
    (ROOT/'results'/f'geo_search_{name}.json').write_text(json.dumps(allout[name],indent=2))
    time.sleep(.5)
