import json,requests,math
from pathlib import Path
for id,inds in [('NCT00045032',[0,4,9,36]),('NCT01779050',[0])]:
 f=Path('data/raw/'+id+'.json')
 if not f.exists():
  r=requests.get('https://clinicaltrials.gov/api/v2/studies/'+id,timeout=20);r.raise_for_status();f.write_text(r.text)
 j=json.loads(f.read_text())
 for i in inds:
  o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][i]
  print(id,i,o['title'][:100],o.get('unitOfMeasure'))
  print('groups',[(g['id'],g['title']) for g in o.get('groups',[])])
  print('denoms',o.get('denoms'))
  print('values',str(o.get('classes'))[:650])
for id,i in [('NCT00045032',0),('NCT00045032',4),('NCT00045032',36),('NCT01275677',0)]:
 j=json.loads(Path('data/raw/'+id+'.json').read_text())
 o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][i]
 v={a['groupId']:float(a['value']) for a in o['classes'][0]['categories'][0]['measurements']}
 print(id,i,'percent',v,'arm1 minus arm0 pp',round(v['OG001']-v['OG000'],2),'ratio',round(v['OG001']/v['OG000'],3))
j=json.loads(Path('data/raw/NCT01275677.json').read_text())
print(j['protocolSection']['eligibilityModule']['eligibilityCriteria'][:1100])
