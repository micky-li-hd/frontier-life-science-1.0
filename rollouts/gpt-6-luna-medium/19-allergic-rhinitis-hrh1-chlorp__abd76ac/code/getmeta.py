import requests,concurrent.futures,csv
def get(n):
 t=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':'GSM'+str(n),'targ':'self','form':'text','view':'brief'},timeout=20).text
 def val(k):
  return [l.split(' = ',1)[1] for l in t.splitlines() if l.startswith(k+' = ')]
 return [val('!Sample_title')[0],val('!Sample_description')[0]]+val('!Sample_characteristics_ch1')[:3]
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex: rows=list(ex.map(get,range(8138434,8138480)))
with open('/app/analysis/metadata.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['subject_visit','sample','tissue','disease','treatment','time']);w.writerows(rows)
print(rows[:3],len(rows))
