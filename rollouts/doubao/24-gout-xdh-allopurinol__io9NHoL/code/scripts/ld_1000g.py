import gzip,json,time
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

root=Path('/app/analysis')
targets={'rs139515054','rs140136459','rs45461698','rs28493055','rs2070293','rs1366817'}
panel=pd.read_csv(root/'raw/1000g_samples.panel',sep='\t')
eur=panel.loc[panel['super_pop']=='EUR','sample'].tolist()
print('EUR samples',len(eur))
url='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
vcf=pysam.VariantFile(url)
print('samples in VCF',len(list(vcf.header.samples)))
missing=[sample for sample in eur if sample not in vcf.header.samples]
print('missing EUR',missing)
arrays={}
records={}
for attempt in range(5):
 try:
  for record in vcf.fetch('2',31_550_000,31_645_000):
   ids=set((record.id or '').split(';'))
   wanted=ids & targets
   if not wanted: continue
   samples=eur
   for alt_index,alt in enumerate(record.alts or []):
    dosage=[]
    for sample in samples:
     alleles=record.samples[sample]['GT']
     if alleles is None or None in alleles: dosage.append(np.nan)
     else: dosage.append(sum(allele==alt_index+1 for allele in alleles))
    key=next(iter(wanted)) if len(wanted)==1 else f'{record.id}_{alt}'
    name=f'{next(iter(wanted))}_{record.ref}_{alt}_{record.pos}'
    arrays[name]=np.array(dosage,dtype=float)
    records[name]={'rsids':sorted(wanted),'grch37_pos':record.pos,'ref':record.ref,'alt':alt,'n':len(dosage),'mean_dosage':float(np.nanmean(dosage)),'af':float(np.nanmean(dosage)/2)}
    print(name,records[name])
  break
 except Exception as error:
  print('fetch retry',attempt+1,repr(error)); time.sleep(3+attempt)

names=list(arrays)
rows=[]
for i,name1 in enumerate(names):
 for name2 in names[i+1:]:
  x,y=arrays[name1],arrays[name2]
  good=np.isfinite(x)&np.isfinite(y)
  if good.sum()<20 or np.std(x[good])==0 or np.std(y[good])==0:
   correlation=None
  else: correlation=float(np.corrcoef(x[good],y[good])[0,1])
  rows.append({'variant1':name1,'variant2':name2,'n':int(good.sum()),'r':correlation,'r2':correlation**2 if correlation is not None else None})
  print('LD',name1,name2,'r',correlation,'r2',correlation**2 if correlation is not None else None)
(root/'results/xdh_ld_1000g_eur.json').write_text(json.dumps({'records':records,'pairs':rows},indent=2))
