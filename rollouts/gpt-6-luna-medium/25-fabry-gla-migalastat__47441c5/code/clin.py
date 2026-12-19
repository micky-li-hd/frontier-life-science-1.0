import requests,json,time
from pathlib import Path
p=Path('data/raw'); base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def call(endpoint,params):
 for i in range(4):
  r=requests.get(base+endpoint,params=params,timeout=90)
  if r.ok:return r
  time.sleep(2)
 r.raise_for_status()
r=call('esearch.fcgi',{'db':'clinvar','term':'GLA[gene]','retmax':20000,'retmode':'json'})
j=r.json()['esearchresult']; print('count',j['count'],'ids',len(j['idlist'])); (p/'clinids.json').write_text(json.dumps(j['idlist']))
ids=j['idlist']
for n in range(0,len(ids),200):
 r=call('esummary.fcgi',{'db':'clinvar','id':','.join(ids[n:n+200]),'retmode':'json'})
 (p/f'clin_{n:05}.json').write_text(r.text)
 time.sleep(.35)
j=json.loads((p/'clin_00000.json').read_text())['result']; k=j['uids'][0]; print('sample',json.dumps(j[k])[:4500])
