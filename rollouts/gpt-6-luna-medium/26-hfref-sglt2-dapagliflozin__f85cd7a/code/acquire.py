"""Fetch public inputs. Run from any directory with requests installed."""
import requests,gzip,os,concurrent.futures,tempfile,time
from pathlib import Path
root=Path('/app/analysis');root.mkdir(parents=True,exist_ok=True)
def get(url):
 for i in range(8):
  try:
   r=requests.get(url,timeout=90);r.raise_for_status();return r.content
  except requests.RequestException:
   time.sleep(2)
 raise RuntimeError(url)
base='https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/'
files=[
 ('gtex.gct',base+'GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz',True),
 ('geo.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/matrix/GSE116250_series_matrix.txt.gz',False),
 ('rpkm.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/suppl/GSE116250_rpkm.txt.gz',False),
 ('map.mrc','https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-34705/map/emd_34705.map.gz',True)]
for p in ['8HEZ','7WMV']:
 files.append((p+'.cif','https://files.rcsb.org/download/'+p+'.cif',False))
for name,url,unzip in files:
 if not (root/name).exists():
  data=get(url);(root/name).write_bytes(gzip.decompress(data) if unzip else data)
# Regional extraction can use the supplied hf_region.tsv. To rebuild it,
# fetch the leading compressed blocks through chromosome 16 and run region.py.
if not (root/'hf_region.tsv').exists():
 url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009541/harmonised/31919418-GCST009541-EFO_0003144.h.tsv.gz'
 def block(i):
  path=root/f'part{i:03}'
  if path.exists():return
  pieces=[]
  for j in range(40):
   start=i*4000000+j*100000
   for attempt in range(8):
    try:
     r=requests.get(url,headers={'Range':f'bytes={start}-{start+99999}'},timeout=45)
     if r.status_code==206 and len(r.content)==100000:break
    except requests.RequestException:pass
    time.sleep(1)
   else:raise RuntimeError(f'Range failed: {start}')
   pieces.append(r.content)
  path.write_bytes(b''.join(pieces))
 with concurrent.futures.ThreadPoolExecutor(8) as ex:list(ex.map(block,range(53)))
