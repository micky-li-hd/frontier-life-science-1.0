#!/usr/bin/env python3
import json
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

DATA=Path('/app/analysis/data')
panel=pd.read_csv(DATA/'1000G_samples.panel',sep='\t',dtype=str)
eur=panel.loc[panel.super_pop=='EUR','sample'].tolist()
print('EUR samples',len(eur))
vcf=pysam.VariantFile(str(DATA/'1000G_chr19.vcf.gz'))
targets={
    'rs35251378': (10459969, 'G', 'A'),
    'rs34536443': (10463118, 'G', 'C'),
    'rs280497': (10464687, 'A', 'G'),
    'rs12720358': (10464540, 'C', 'T'),
    'rs12720356': (10469975, 'A', 'C'),
    'rs12720250': (10479814, 'G', 'T'),
}
found={}
for rec in vcf.fetch('19',10_440_000,10_520_000):
    hit={name for name,(pos,ref,alt) in targets.items() if rec.pos==pos and rec.ref==ref and rec.alts==(alt,)}
    if not hit:
        continue
    if len(rec.alts or ()) != 1:
        print('skip multiallelic',rec.id,rec.pos,rec.alts)
        continue
    gt=[]
    for sample in eur:
        alleles=rec.samples[sample]['GT']
        if alleles is None or any(a is None for a in alleles):
            gt.append(np.nan)
        else:
            gt.append(sum(a==1 for a in alleles))
    x=np.array(gt,dtype=float)
    for rs in hit:
        found[rs]={'pos_hg19':rec.pos,'ref':rec.ref,'alt':rec.alts[0],'dosage':x}
        print(rs,rec.pos,rec.ref,rec.alts[0],'n',np.sum(~np.isnan(x)),'alt_freq',np.nanmean(x)/2)
print('found',sorted(found))
res=[]
for a in found:
    for b in found:
        if a>=b: continue
        x,y=found[a]['dosage'],found[b]['dosage']
        ok=np.isfinite(x)&np.isfinite(y)
        r=np.corrcoef(x[ok],y[ok])[0,1]
        res.append({'variant1':a,'variant2':b,'n':int(ok.sum()),'r':r,'r2':r*r})
        print(f'LD {a} {b}: r={r:.4f} r2={r*r:.4f} n={ok.sum()}')
(DATA.parent/'results'/'ld_targets_1000G_EUR.json').write_text(json.dumps(res,indent=2))
# Save dosage matrix for any downstream conditional analysis.
if found:
    out=pd.DataFrame({rs:v['dosage'] for rs,v in found.items()},index=eur)
    out.index.name='sample'
    out.to_csv(DATA/'ld_target_dosages.tsv',sep='\t')
