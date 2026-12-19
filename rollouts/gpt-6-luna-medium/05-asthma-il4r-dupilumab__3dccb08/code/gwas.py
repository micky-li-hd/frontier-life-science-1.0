import requests,gzip,io
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006862/harmonised/29273806-GCST006862-EFO_0000270.h.tsv.gz'
r=requests.get(u,stream=True,timeout=60);r.raise_for_status()
r.raw.decode_content=False
f=io.TextIOWrapper(gzip.GzipFile(fileobj=r.raw))
h=next(f); print(h,flush=True)
cols=h.strip().split('\t')
out=open('/app/analysis/tables/asthma_il4r.tsv','w');out.write(h)
n=0
for line in f:
 v=line.rstrip().split('\t')
 try:
  chrom=v[cols.index('hm_chrom')];pos=int(v[cols.index('hm_pos')])
  if chrom in ['16','chr16'] and 26800000<pos<27900000:
   out.write(line);n+=1
 except (ValueError,IndexError):pass
print('retained',n,flush=True)
