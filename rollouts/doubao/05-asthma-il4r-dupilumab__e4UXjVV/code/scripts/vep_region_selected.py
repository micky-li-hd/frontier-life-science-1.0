import requests,json,time
from pathlib import Path
# VEP region endpoint with explicit ALT; canonical transcript only in printed summary.
variants=[('rs144651842',16,27344903,'G','A'),('rs117304401',16,27278081,'T','G'),('rs74630264',16,27305654,'G','A'),('rs2283563',16,27335033,'T','C'),('rs76715626',16,27386721,'T','C')]
out={}
s=requests.Session();s.headers.update({'Accept':'application/json','Content-Type':'application/json','User-Agent':'Mozilla/5.0'})
for rs,chrom,pos,ref,alt in variants:
 # POST supports explicit HGVS-like variant strings and avoids rsID endpoint failures.
 payload={'variants':[f'{chrom} {pos} . {ref} {alt} . . .']}
 for attempt in range(4):
  try:
   r=s.post('https://rest.ensembl.org/vep/human/region',json=payload,timeout=60)
   if r.status_code==200: break
   print(rs,'status',r.status_code,'attempt',attempt+1)
  except Exception as e: print(rs,'error',repr(e),'attempt',attempt+1)
  time.sleep(3)
 else:
  print(rs,'FAILED');continue
 out[rs]=r.json();print('\n',rs,pos,ref,alt)
 for rec in r.json():
  print('most_severe',rec.get('most_severe_consequence'),'allele',rec.get('allele_string'))
  cs=[c for c in rec.get('transcript_consequences',[]) if c.get('transcript_id')=='ENST00000395762']
  if not cs: cs=[c for c in rec.get('transcript_consequences',[]) if c.get('gene_id')=='ENSG00000077238'][:2]
  for c in cs:
   print({k:c.get(k) for k in ['transcript_id','gene_id','consequence_terms','amino_acids','protein_start','codons','hgvsc','hgvsp']})
 time.sleep(1)
Path('/app/analysis/results/ensembl_vep_region_selected.json').write_text(json.dumps(out,indent=2))
