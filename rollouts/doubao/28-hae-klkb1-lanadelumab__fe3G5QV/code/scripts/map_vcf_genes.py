import pandas as pd, requests, json, time
v=pd.read_csv('analysis/tables/hae_cohort_variant_counts.tsv',sep='\t')
out=[]; raw={}
s=requests.Session()
for r in v.itertuples():
 url=f'https://grch37.rest.ensembl.org/overlap/region/human/{r.chrom.replace("chr","")}:{r.pos}-{r.pos}?feature=gene;content-type=application/json'
 for attempt in range(4):
  resp=s.get(url,timeout=60)
  if resp.status_code==200: break
  time.sleep(2)
 try: genes=resp.json()
 except Exception: genes=[]
 raw[r.rsid]=genes
 names=';'.join(sorted({g.get('external_name','') for g in genes if g.get('biotype')=='protein_coding'}))
 out.append(dict(rsid=r.rsid,chrom=r.chrom,pos=r.pos,genes=names))
 print(r.rsid,names)
 time.sleep(.2)
json.dump(raw,open('data/raw/ensembl_vcf_gene_overlaps.json','w'),indent=2)
m=pd.DataFrame(out); m.to_csv('analysis/tables/hae_vcf_gene_map.tsv',sep='\t',index=False)
