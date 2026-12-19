import requests, pathlib
p=pathlib.Path('/app/data/raw');p.mkdir(exist_ok=True)
for id in ['6WG8','6WGB','6WGK','6WGJ','6WGL','1IAR','3BPO','3BPN']:
 try:
  r=requests.get(f'https://files.rcsb.org/download/{id}.cif',timeout=30);print(id,r.status_code,len(r.content))
  if r.ok:(p/f'{id}.cif').write_bytes(r.content)
 except Exception as e:print(e)
