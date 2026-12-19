import requests,json,time
from pathlib import Path
ids=['rs144651842','rs117304401','rs74630264','rs2283563','rs3024560','rs1805010','rs6498011','rs3024556','rs1981551','rs76715626']
s=requests.Session(); s.headers.update({'Content-Type':'application/json','Accept':'application/json','User-Agent':'Mozilla/5.0'})
out={}
for rs in ids:
 u=f'https://rest.ensembl.org/vep/human/id/{rs}'
 try:
  r=s.get(u,timeout=45)
  print(rs,r.status_code,len(r.content))
  if r.ok:
   out[rs]=r.json()
   for rec in r.json():
    cs=[c for c in rec.get('transcript_consequences',[]) if c.get('gene_id')=='ENSG00000077238']
    print(' ',rec.get('input_id'),rec.get('start'),rec.get('end'),rec.get('allele_string'),'most_severe',rec.get('most_severe_consequence'))
    for c in cs:
     print('   ',c.get('transcript_id'),c.get('consequence_terms'),c.get('amino_acids'),c.get('protein_start'),c.get('codons'),c.get('hgvsp'),c.get('hgvsc'))
  else: print(r.text[:500])
 except Exception as e: print(rs,repr(e))
 time.sleep(.4)
Path('/app/analysis/results/ensembl_vep_selected.json').write_text(json.dumps(out,indent=2))
