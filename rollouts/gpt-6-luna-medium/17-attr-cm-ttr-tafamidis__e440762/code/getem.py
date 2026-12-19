import requests,pathlib,concurrent.futures
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
p=pathlib.Path('/app/data/raw')
def run(i):
 try:
  f=p/(i+'.cif')
  if not f.exists():
   r=requests.get('https://files.rcsb.org/download/'+i+'.cif',timeout=55);r.raise_for_status();f.write_bytes(r.content)
  d=MMCIF2Dict(str(f))
  return (i,d.get('_em_entity_assembly.details'),d.get('_entity_src_nat.tissue'),d.get('_entity_src_nat.pdbx_organ'),d.get('_entity_poly.pdbx_seq_one_letter_code_can',[''])[0].replace('\n','')[23:40])
 except Exception as e:return (i,str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
 for x in ex.map(run,['8ADE','8G9R','8E7D','8GBR','8PKE','7OB4','8VE0','8Z9V','8E7J','8TDN']):print(x)
