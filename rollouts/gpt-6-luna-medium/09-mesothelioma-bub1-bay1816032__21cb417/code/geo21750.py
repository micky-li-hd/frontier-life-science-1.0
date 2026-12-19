import requests,re,time,os,csv
out='/app/analysis/tables/geo21750.csv'
series=['GSE21750']
probes=['209642_at','216275_at','216277_at','203362_s_at','204822_at']
if os.path.exists(out): os.remove(out)
for ser in series:
 try:
  r=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':ser,'targ':'self','form':'text','view':'full'},timeout=25)
  ids=re.findall(r'!Series_sample_id = (GSM\d+)',r.text)
  print(ser,len(ids),flush=True)
  for acc in ids:
   for attempt in range(3):
    try:
     time.sleep(0.5)
     r=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':acc,'targ':'self','form':'text','view':'full'},timeout=30)
     r.raise_for_status(); t=r.text
     title=re.search(r'!Sample_title = ([^\r\n]+)',t).group(1)
     src=re.search(r'!Sample_source_name_ch1 = ([^\r\n]+)',t).group(1)
     tab=t.split('!sample_table_begin')[-1].split('!sample_table_end')[0]
     vals={}
     for line in tab.splitlines():
      v=line.split('\t')
      if len(v)==2 and v[0].lower() in probes:vals[v[0].lower()]=float(v[1])
     if not vals:raise ValueError('no probes')
     with open(out,'a',newline='') as f:
      w=csv.writer(f)
      if f.tell()==0:w.writerow(['series','accession','title','source']+probes)
      w.writerow([ser,acc,title,src]+[vals.get(p,'') for p in probes])
     print(acc,title[:50],flush=True);break
    except Exception as e:print(acc,'retry',str(e)[:100],flush=True)
 except Exception as e:print(ser,e,flush=True)
