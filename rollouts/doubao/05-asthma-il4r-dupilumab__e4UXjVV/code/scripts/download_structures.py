from pathlib import Path
import requests, concurrent.futures, hashlib, json
out=Path('/app/analysis/data/structures'); out.mkdir(parents=True,exist_ok=True)
ids=['6WG8','6WGB','6WGJ','6WGK','6WGL','1IAR','3BPO','1ITM','1HUL','3G9V','4QFE','5UV8']
s=requests.Session(); s.headers['User-Agent']='Mozilla/5.0'
def fetch(pdb):
 p=out/f'{pdb}.pdb'
 if not p.exists() or p.stat().st_size<1000:
  r=s.get(f'https://files.rcsb.org/download/{pdb}.pdb',timeout=60)
  print(pdb,r.status_code,len(r.content))
  if r.ok: p.write_bytes(r.content)
  return pdb,r.status_code,len(r.content)
 return pdb,'cached',p.stat().st_size
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
 for result in ex.map(fetch,ids): print(result)
manifest={}
for p in sorted(out.glob('*.pdb')):
 manifest[p.name]={'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
Path('/app/analysis/results/structure_download_manifest.json').write_text(json.dumps(manifest,indent=2))
