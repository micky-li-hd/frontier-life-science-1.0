import requests,time,re,sys
from pathlib import Path
ROOT=Path('/app/analysis')
ua='Mozilla/5.0 (raw sample metadata analysis)'
for gse in sys.argv[1:]:
 out=ROOT/'data'/f'{gse}_samples_brief.soft'
 if not out.exists() or out.stat().st_size<1000:
  url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
  for attempt in range(6):
   try:
    r=requests.get(url,params={'acc':gse,'targ':'gsm','form':'text','view':'brief'},headers={'User-Agent':ua},timeout=60)
    r.raise_for_status()
    if '^SAMPLE' not in r.text: raise RuntimeError('no SAMPLE records')
    out.write_text(r.text); break
   except Exception as e:
    print(gse,'retry',attempt,type(e).__name__,flush=True); time.sleep(1+attempt)
  else:
   print(gse,'FAILED',flush=True); continue
  time.sleep(.5)
 text=out.read_text(errors='replace')
 blocks=re.split(r'(?=^\^SAMPLE)',text,flags=re.M)
 rows=[]
 for b in blocks:
  m=re.search(r'^\^SAMPLE = (\S+)',b,re.M)
  if not m: continue
  gsm=m.group(1)
  def field(key):
   vals=re.findall(rf'^!Sample_{key} = (.*)$',b,re.M)
   return ' | '.join(vals)
  rows.append((gsm,field('title'),field('source_name_ch1'),field('characteristics_ch1'),field('supplementary_file')))
 with (ROOT/'tables'/f'{gse}_sample_metadata.tsv').open('w') as f:
  f.write('GSM\ttitle\tsource\tcharacteristics\tsupplementary_files\n')
  for row in rows: f.write('\t'.join(x.replace('\t',' ').replace('\n',' ') for x in row)+'\n')
 print(f'== {gse}: {len(rows)} samples ==')
 for gsm,title,source,char,supp in rows:
  print(f'{gsm}\t{title}\t{source}\t{char}')
