#!/usr/bin/env python3
import json,re,time,requests
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; OUT=ROOT/'analysis/results'
S=requests.Session(); base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
queries={
 'dms':'influenza[All Fields] AND "deep mutational scanning"[All Fields]',
 'polymerase_mut':'influenza[All Fields] AND (polymerase[All Fields] OR PA[All Fields]) AND (mutant library[All Fields] OR mutational library[All Fields] OR comprehensive mutagenesis[All Fields])',
 'baloxavir':'baloxavir[All Fields]',
}
allmeta={}
for name,q in queries.items():
 r=S.get(base+'esearch.fcgi',params={'db':'sra','term':q,'retmax':1000,'retmode':'json'},timeout=120); r.raise_for_status()
 d=r.json()['esearchresult']; ids=d['idlist']; print(name,'count',d['count'],'retrieved',len(ids),flush=True)
 rows=[]
 for start in range(0,len(ids),100):
  chunk=ids[start:start+100]
  for attempt in range(5):
   rr=S.get(base+'esummary.fcgi',params={'db':'sra','id':','.join(chunk),'retmode':'json'},timeout=120)
   if rr.status_code==200: break
   time.sleep(2*(attempt+1))
  rr.raise_for_status(); sd=rr.json()['result']
  for uid in sd.get('uids',[]):
   x=sd[uid]; xml=x.get('expxml','')
   title=re.search(r'<Title>(.*?)</Title>',xml,re.S)
   study=re.search(r'<Study acc="([^"]+)"[^>]*name="([^"]*)"',xml)
   exp=re.search(r'<Experiment acc="([^"]+)"',xml)
   bioproj=re.search(r'<Bioproject>([^<]+)</Bioproject>',xml)
   runs=re.findall(r'<Run acc="([^"]+)"',x.get('runs',''))
   lib=re.search(r'<LIBRARY_NAME>(.*?)</LIBRARY_NAME>',xml,re.S)
   row={'uid':uid,'title':title.group(1) if title else '',
        'study_acc':study.group(1) if study else '', 'study_name':study.group(2) if study else '',
        'experiment_acc':exp.group(1) if exp else '', 'bioproject':bioproj.group(1) if bioproj else '',
        'library':lib.group(1) if lib else '', 'runs':';'.join(runs),'xml':xml}
   rows.append(row)
  time.sleep(.4)
 (OUT/f'sra_{name}_metadata.json').write_text(json.dumps(rows,indent=2))
 allmeta[name]=rows
 print('saved',len(rows),flush=True)
 # Print likely PA/polymerase/baloxavir rows only.
 for row in rows:
  text=(row['title']+' '+row['study_name']+' '+row['library']).lower()
  if any(k in text for k in ['polymerase','pa ','pa-','pa_','endonuclease','baloxavir','i38','segment 3']):
   print('LIKELY',name,row['experiment_acc'],row['bioproject'],row['runs'],'|',row['title'],'|',row['study_name'],'|',row['library'])
