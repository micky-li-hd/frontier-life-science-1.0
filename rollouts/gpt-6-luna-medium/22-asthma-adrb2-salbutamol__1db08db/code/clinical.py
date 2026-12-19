import json
for n in ['NCT02584257','NCT06644924']:
 j=json.load(open('data/raw/'+n+'.json'))
 print(n)
 for o in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
  if n=='NCT06644924' and 'Compared With Placebo' not in o['title']: continue
  if n=='NCT02584257':
   print(o['title'],o['unitOfMeasure'])
   vals={m['groupId']:float(m['value']) for m in o['classes'][0]['categories'][0]['measurements']}
   print('means',vals)
   for g in list(vals)[1:]: print(g,'minus placebo',round(vals[g]-vals['OG000'],3))
  else:
   print(o['title'])
  for a in o.get('analyses',[]):
   print('reported contrast',a.get('groupIds'),a.get('paramValue'),a.get('ciLowerLimit'),a.get('ciUpperLimit'))
