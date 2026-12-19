import requests,json,time
aids=json.load(open('analysis/data/pubchem_migalastat_aids.json'))['InformationList']['Information'][0]['AID']
S=requests.Session(); rows=[]
for i in range(0,len(aids),20):
 b=aids[i:i+20]
 for attempt in range(4):
  r=S.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+','.join(map(str,b))+'/summary/JSON',timeout=120)
  if r.ok and 'AssaySummaries' in r.text: break
  print('retry',i,r.status_code,len(r.text),flush=True); time.sleep(2**attempt)
 r.raise_for_status()
 x=r.json()['AssaySummaries']['AssaySummary']
 for a in x:
  rows.append({'AID':a['AID'],'Name':a.get('Name',''),'SourceName':a.get('SourceName',''),'Method':a.get('Method',''),'Target':a.get('Target',[])})
 print(i+len(b),len(x),flush=True); time.sleep(.25)
json.dump(rows,open('analysis/data/pubchem_assay_metadata.json','w'),indent=2)
with open('analysis/out/pubchem_assay_names.txt','w') as f:
 for a in rows:
  targets=';'.join(t.get('Name','') for t in a['Target'])
  line=f"{a['AID']}\t{a['Name']}\t{targets}"
  f.write(line+'\n')
print('saved',len(rows))
