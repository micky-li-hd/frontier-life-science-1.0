#!/usr/bin/env python3
import json
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

DATA=Path('/app/analysis/data'); RES=DATA.parent/'results'
lo,hi=10_261_209,10_691_352
g=pd.read_csv(DATA/'GCST90472771_TYK2_region_hg19.tsv',sep='\t')
g=g[(g.base_pair_location>=lo)&(g.base_pair_location<=hi)]
g=g[g.standard_error>0]
print('GWAS rows window',len(g))
lookup={}
for r in g.itertuples():
    lookup[(r.base_pair_location,r.effect_allele,r.other_allele)]=r

panel=pd.read_csv(DATA/'1000G_samples.panel',sep='\t',dtype=str)
eur=panel.loc[panel.super_pop=='EUR','sample'].tolist()
vcf=pysam.VariantFile(str(DATA/'1000G_chr19.vcf.gz'))
records=[]; dosages=[]
for rec in vcf.fetch('19',lo,hi):
    if len(rec.alts or ())!=1 or len(rec.ref)!=1 or len(rec.alts[0])!=1:
        continue
    ref,alt=rec.ref,rec.alts[0]
    row=None; sign=None
    for ea,oa,sgn in [(alt,ref,1),(ref,alt,-1)]:
        key=(rec.pos,ea,oa)
        if key in lookup:
            row=lookup[key]; sign=sgn; break
    if row is None: continue
    gt=[]
    for sample in eur:
        alleles=rec.samples[sample]['GT']
        if alleles is None or any(a is None for a in alleles): gt.append(np.nan)
        else: gt.append(float(sum(a==1 for a in alleles)))
    x=np.asarray(gt,dtype=float)
    if np.isnan(x).any(): x[np.isnan(x)]=np.nanmean(x)
    af=x.mean()/2
    maf=min(af,1-af)
    if maf<0.01 or x.std()==0: continue
    z=sign*row.beta/row.standard_error
    records.append({'pos':rec.pos,'ref':ref,'alt':alt,'maf':maf,'af_alt':af,'beta':sign*row.beta,
                    'se':row.standard_error,'z':z,'p':row.p_value,'N_eff':row.cum_eff_sample_size})
    dosages.append(x)
D=pd.DataFrame(records)
X=np.vstack(dosages).T
print('matched variants',len(D),'dosage matrix',X.shape)
# Remove exact duplicate variant rows, if any.
D['variant_key']=D.pos.astype(str)+'_'+D.ref+'_'+D.alt
dup=D.variant_key.duplicated(keep=False)
if dup.any():
    print('duplicates',dup.sum())
    D=D.drop_duplicates('variant_key',keep='first').reset_index(drop=True)
    # Rebuild X by corresponding indices is cumbersome; duplicates rare/none.
    assert len(D)==X.shape[1]
R=np.corrcoef(X,rowvar=False)
R=(R+R.T)/2
np.fill_diagonal(R,1)
D.to_csv(RES/'susie_gwas_variants.tsv',sep='\t',index=False)
np.save(RES/'susie_ld_EUR.npy',R.astype(np.float64))
print('LD matrix',R.shape,'range offdiag',R[~np.eye(len(R),dtype=bool)].min(),R[~np.eye(len(R),dtype=bool)].max())
print('top GWAS variants')
print(D.sort_values('p').head(20)[['pos','ref','alt','maf','beta','se','z','p']].to_string(index=False))
