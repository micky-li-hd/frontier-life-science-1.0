import requests,concurrent.futures,re,csv,io
rows=[l.split('\t') for l in open('paired_meta.tsv')]
def get(row):
 a=row[0]
 for _ in range(3):
  try:
   r=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':a,'targ':'self','form':'text','view':'full'},timeout=35)
   m=re.search(r'^ILMN_1743032\t([^\t\r\n]+)',r.text,re.M)
   if m:return [a,next((s.split(' = ',1)[1] for s in row if s.startswith('!Sample_title')),''),m.group(1)]
  except:pass
 return [a,'','']
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:out=list(ex.map(get,rows))
with open('paired_ctss.csv','w') as f:
 w=csv.writer(f);w.writerow(['accession','title','value']);w.writerows(out)
print('retrieved',sum(bool(x[2]) for x in out),'of',len(out))
