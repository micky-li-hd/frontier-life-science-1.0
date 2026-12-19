import requests, pathlib
p=pathlib.Path('data/raw');p.mkdir(exist_ok=True,parents=True)
def get(url,name):
 f=p/name
 if not f.exists():
  r=requests.get(url,timeout=120);r.raise_for_status();f.write_bytes(r.content)
 print(name,f.stat().st_size)
for id in ['1EQG','4PH9']:
 get(f'https://files.rcsb.org/download/{id}.pdb',id+'.pdb')
for acc,sub,name in [('GSE268606','suppl','GSE268606_Kantarci_RNAseq_FPKM.xlsx'),('GSE253438','suppl','GSE253438_counts_per_sample_acute_trap_brain_031723.csv.gz'),('GSE253438','matrix','GSE253438_series_matrix.txt.gz'),('GSE34673','matrix','GSE34673_series_matrix.txt.gz'),('GSE193015','suppl','GSE193015_RAW.tar'),('GSE193015','matrix','GSE193015_series_matrix.txt.gz')]:
 get(f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/{sub}/{name}',name)
