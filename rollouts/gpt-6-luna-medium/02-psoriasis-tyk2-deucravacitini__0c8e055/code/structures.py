import requests,concurrent.futures,collections,os
ids='3LXN 3LXP 3NYX 3NZ0 3ZON 4GFO 4GIH 4GII 4GJ2 4GJ3 4GVJ 4OLI 4PO6 4PY1 4WOV 5C01 5C03 5F1Z 5F20 5TKD 5WAL 6AAM 6DBK 6DBM 6NSL 6NZE 6NZF 6NZH 6NZP 6NZQ 6NZR 6OVA 6VNS 6VNV 6VNX 6VNY 6X8F 6X8G 7AX4 7K7O 7K7Q 7UYR 7UYS 7UYT 7UYU 8EXN 8EYC 8S98 8S99 8S9A 8TB5 8TB6'.split()
os.makedirs('/app/data/raw/pdb',exist_ok=True)
def get(i):
 try:
  r=requests.get(f'https://files.rcsb.org/download/{i}.pdb',timeout=30)
  if r.status_code!=200:return
  open(f'/app/data/raw/pdb/{i}.pdb','w').write(r.text)
  lig=collections.defaultdict(set)
  for l in r.text.splitlines():
   if l.startswith('HETATM') and l[76:78].strip() not in ['H','D']:
    lig[(l[17:20].strip(),l[21:26])].add(l[12:16].strip())
  return i,[(k[0],len(v)) for k,v in lig.items() if len(v)>=25]
 except Exception as e:return i,str(e)
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
 for x in ex.map(get,ids):
  if x and x[1]: print(x)
