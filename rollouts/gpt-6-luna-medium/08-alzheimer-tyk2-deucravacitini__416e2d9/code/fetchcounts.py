import requests,time,os
for g,n in [('GSE146102','GSE146102_Table_Normalized_counts_RN19132_AEC.txt.gz'),('GSE146103','GSE146103_Table_Normalized_counts_RN19132_NPh.txt.gz')]:
 u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/{g}/suppl/{n}'
 for i in range(12):
  try:
   r=requests.get(u,timeout=45)
   if r.ok and r.content[:2]==bytes([31,139]):
    open('/app/data/raw/'+n,'wb').write(r.content);print(g,len(r.content),flush=True);break
   print(g,r.status_code,len(r.content),flush=True)
  except Exception as e:print(g,str(e)[:100],flush=True
 )
  time.sleep(3)
