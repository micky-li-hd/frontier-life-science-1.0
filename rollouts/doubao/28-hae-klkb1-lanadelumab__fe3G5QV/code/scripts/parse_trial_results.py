import json, pandas as pd
j=json.load(open('data/raw/ctgov_lanadelumab_studies.json'))
rows=[]; analysis_rows=[]
for s in j['studies']:
 nct=s['protocolSection']['identificationModule']['nctId']
 if nct not in ['NCT02586805','NCT04206605','NCT04444895']: continue
 om=s.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])
 for oi,o in enumerate(om):
  if o.get('type')!='PRIMARY' and oi not in [2,3]: continue
  # only attack rate/count outcomes
  if 'attack' not in o.get('title','').lower(): continue
  groups={g['id']:g['title'] for g in o.get('groups',[])}
  den={d['units']:{c['groupId']:c['value'] for c in d.get('counts',[])} for d in o.get('denoms',[])}
  for cl in o.get('classes',[]):
   for cat in cl.get('categories',[]):
    for m in cat.get('measurements',[]):
     rows.append(dict(nct=nct,outcome_index=oi,type=o.get('type'),title=o.get('title'),timeframe=o.get('timeFrame'),
      unit=o.get('unitOfMeasure'),param=o.get('paramType'),group_id=m['groupId'],group=groups.get(m['groupId']),
      n=den.get('Participants',{}).get(m['groupId']),value=m.get('value'),lower=m.get('lowerLimit'),upper=m.get('upperLimit')))
  for a in o.get('analyses',[]):
   analysis_rows.append(dict(nct=nct,outcome_index=oi,title=o.get('title'),group_ids=';'.join(a.get('groupIds',[])),
    param_type=a.get('paramType'),param_value=a.get('paramValue'),lower=a.get('ciLowerLimit'),upper=a.get('ciUpperLimit'),
    p=a.get('pValue'),method=a.get('statisticalMethod'),description=a.get('otherAnalysisDescription')))
r=pd.DataFrame(rows); a=pd.DataFrame(analysis_rows)
r.to_csv('analysis/tables/trial_attack_outcomes.tsv',sep='\t',index=False)
a.to_csv('analysis/tables/trial_attack_analyses.tsv',sep='\t',index=False)
for nct in r.nct.unique():
 print('\n###',nct)
 print(r[r.nct==nct][['outcome_index','title','group','n','value','lower','upper','unit','param']].to_string(index=False))
 print('ANALYSES')
 print(a[a.nct==nct][['outcome_index','group_ids','param_type','param_value','lower','upper','p','method']].to_string(index=False))
# independently compute rate ratios for HELP primary
x=r[(r.nct=='NCT02586805')&(r.outcome_index==0)].copy()
x['value']=x.value.astype(float)
placebo=x[x.group.str.startswith('Placebo')].value.iloc[0]
print('\nHELP derived vs placebo')
for row in x.itertuples():
 if not row.group.startswith('Placebo'):
  rr=row.value/placebo
  print(row.group,'rate',row.value,'RR',round(rr,4),'reduction_pct',round(100*(1-rr),2))
