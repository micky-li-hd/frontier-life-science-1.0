#!/usr/bin/env python3
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path('/app/analysis')
DATA=ROOT/'data'; RES=ROOT/'results'
rows=[]
g=pd.read_csv(DATA/'GCST90472771_TYK2_region_hg38.tsv',sep='\t')
for rs in ['rs34536443','rs12720356','rs35251378','rs2304256']:
    hit=g[g.rsid==rs]
    assert len(hit)==1
    r=hit.iloc[0]
    alt=r.variant_id.split('_')[3]
    assert r.effect_allele==alt
    beta=float(r.beta); se=float(r.standard_error)
    rows.append(dict(dataset='GCST90472771',build='GRCh38',rsid=rs,pos=int(r.base_pair_location),
        effect=r.effect_allele,other=r.other_allele,beta=beta,se=se,p=float(r.p_value),
        OR=np.exp(beta),lo=np.exp(beta-1.96*se),hi=np.exp(beta+1.96*se),n_eff=r.cum_eff_sample_size))
f=pd.read_csv(DATA/'finngen_R10_psoriasis_TYK2_region.tsv',sep='\t')
for rs in ['rs34536443','rs12720356','rs35251378','rs2304256']:
    hit=f[f.rsids.fillna('').str.split(',').apply(lambda values:rs in values)]
    assert len(hit)==1
    r=hit.iloc[0]
    beta=float(r.beta); se=float(r.sebeta)
    rows.append(dict(dataset='FinnGen_R10',build='GRCh38',rsid=rs,pos=int(r.pos),
        effect=r.alt,other=r.ref,beta=beta,se=se,p=float(r.pval),
        OR=np.exp(beta),lo=np.exp(beta-1.96*se),hi=np.exp(beta+1.96*se),n_eff=np.nan))
out=pd.DataFrame(rows)
out.to_csv(RES/'association_or_ci.tsv',sep='\t',index=False)
print(out.to_string(index=False,float_format=lambda value:f'{value:.8g}'))
