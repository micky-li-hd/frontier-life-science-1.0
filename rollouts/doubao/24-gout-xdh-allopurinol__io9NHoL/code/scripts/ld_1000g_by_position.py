import json,time
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

root=Path('/app/analysis')
targets={
 31_573_390:('rs28493055','G','T'),
 31_592_403:('rs1366817','A','G'),
 31_592_895:('rs2070293','C','T'),
 31_617_018:('rs140136459','T','G'),
}
panel=pd.read_csv(root/'raw/1000g_samples.panel',sep='\t')
samples=panel.loc[panel['super_pop']=='EUR','sample'].tolist()
url='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
variants={}
for attempt in range(5):
 try:
  vcf=pysam.VariantFile(url)
  for record in vcf.fetch('2',31_550_000,31_645_000):
   if record.pos not in targets: continue
   rsid,expected_ref,expected_alt=targets[record.pos]
   print('found',record.pos,rsid,record.ref,record.alts,flush=True)
   for alt_index,alt in enumerate(record.alts or []):
    dosages=[]
    for sample in samples:
     genotype=record.samples[sample]['GT']
     if genotype is None or None in genotype: dosages.append(np.nan)
     else: dosages.append(sum(allele==alt_index+1 for allele in genotype))
    name=f'{rsid}_pos{record.pos}_{record.ref}>{alt}'
    variants[name]=np.asarray(dosages,float)
    print(name,'AF',np.nanmean(dosages)/2,'nonzero',np.nansum(np.asarray(dosages)>0),flush=True)
  break
 except Exception as error:
  print('retry',attempt+1,repr(error),flush=True); time.sleep(3+attempt)

pairs=[]
names=list(variants)
for index,name1 in enumerate(names):
 for name2 in names[index+1:]:
  x,y=variants[name1],variants[name2]
  valid=np.isfinite(x)&np.isfinite(y)
  correlation=float(np.corrcoef(x[valid],y[valid])[0,1]) if np.std(x[valid]) and np.std(y[valid]) else None
  pair={'variant1':name1,'variant2':name2,'n':int(valid.sum()),'r':correlation,'r2':correlation**2 if correlation is not None else None}
  pairs.append(pair); print('pair',pair,flush=True)
(root/'results/xdh_ld_1000g_eur_by_position.json').write_text(json.dumps({'grch37_targets':targets,'pairs':pairs},indent=2))
