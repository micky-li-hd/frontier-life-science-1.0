import requests,os
for p in ['9HTF','9HTG','9I8P','9TPJ','9TPK','9TPL','9YOP','9YP4','9YRG','9YRH']:
 path='/app/analysis/'+p+'.cif'
 if not os.path.exists(path):
  r=requests.get('https://files.rcsb.org/download/'+p+'.cif',timeout=45);r.raise_for_status()
  open(path,'wb').write(r.content)
