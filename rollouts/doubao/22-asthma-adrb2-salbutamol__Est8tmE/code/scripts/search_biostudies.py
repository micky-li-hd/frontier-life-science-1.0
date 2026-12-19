import json,time,requests
from pathlib import Path
h={'User-Agent':'Mozilla/5.0'}
terms=['albuterol','salbutamol','"beta-2 agonist"','"β2 agonist"','ADRB2','"adrenergic receptor" AND airway','bronchodilator','bronchoconstriction','methacholine','isoproterenol','forskolin AND airway','"airway smooth muscle" AND cAMP','propranolol AND airway','"ICI 118551"','atenolol AND airway','"bronchodilator response"','"lung function" AND albuterol']
out={}
for term in terms:
 q=f'{term} AND accession:E-GEOD-*'
 try:
  r=requests.get('https://www.ebi.ac.uk/biostudies/api/v1/search',params={'query':q,'pageSize':100},headers=h,timeout=60)
  d=r.json(); hits=d.get('hits',[])
  out[q]={'total':d.get('totalHits'),'hits':[{'accession':x.get('accession'),'title':x.get('title')} for x in hits]}
  print('\nQUERY',q,'TOTAL',d.get('totalHits'))
  for x in hits: print(x.get('accession'),'|',x.get('title','')[:220])
 except Exception as e:
  print('ERR',q,type(e).__name__,str(e)[:150]); out[q]={'error':repr(e)}
 time.sleep(.3)
Path('/app/analysis/data/biostudies_geo_searches.json').write_text(json.dumps(out,indent=2))
