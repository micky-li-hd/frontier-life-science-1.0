import requests,time,json
u='https://gtexportal.org/api/v2/association/singleTissueEqtl'
out=[]
for page in range(100):
 for attempt in range(4):
  try:
   r=requests.get(u,params={'gencodeId':'ENSG00000131473.16','datasetId':'gtex_v8','itemsPerPage':250,'page':page},timeout=40);r.raise_for_status();j=r.json();break
  except Exception as e: print('retry',str(e)[:100],flush=True);time.sleep(1)
 else:break
 out.extend(j['data']);print(page,j['paging_info'],flush=True)
 if page+1>=j['paging_info']['numberOfPages']:break
json.dump(out,open('/app/analysis/eqtl.json','w'))
print('total',len(out));print('example',out[:1])
