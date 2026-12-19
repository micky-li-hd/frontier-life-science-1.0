import pysam,pandas as pd,numpy as np,time,json
from pathlib import Path
url='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz'
panel=pd.read_csv('/app/analysis/data/1000g_samples.panel',sep='\t')
eur=panel.loc[panel.super_pop.eq('EUR'),'sample'].tolist(); fin=panel.loc[panel['pop'].eq('FIN'),'sample'].tolist()
print('EUR samples',len(eur),'FIN',len(fin),flush=True)
merged=pd.read_csv('/app/analysis/data/merged_GTEx_v10_blood_QTD000356.tsv',sep='\t',low_memory=False)
wanted={(int(r.position),r.e_ref,r.e_alt) for r in merged.itertuples()}
print('wanted',len(wanted),flush=True)
t=time.time(); vf=pysam.VariantFile(url)
contigs=list(vf.header.contigs); print('samples available',len(list(vf.header.samples)),'first contigs',contigs[:5],flush=True)
contig='chr16' if 'chr16' in contigs else '16'
print('using contig',contig,flush=True)
vf.subset_samples(eur) if hasattr(vf,'subset_samples') else None
records=[]; eur_dos=[]; fin_dos=[]; seen=set(); nrec=0
for rec in vf.fetch(contig,26800000,27900000):
 nrec+=1
 if len(rec.alts or [])!=1 or len(rec.ref)!=1 or len(rec.alts[0])!=1: continue
 key=(rec.pos,rec.ref,rec.alts[0])
 if key not in wanted or key in seen: continue
 try:
  de=np.array([sum(rec.samples[s].get('GT') or (None,None)) if all(a is not None for a in (rec.samples[s].get('GT') or ())) else np.nan for s in eur],dtype=float)
  df=np.array([sum(rec.samples[s].get('GT') or (None,None)) if all(a is not None for a in (rec.samples[s].get('GT') or ())) else np.nan for s in fin],dtype=float)
 except Exception as e:
  print('skip genotype',key,repr(e)); continue
 if np.isnan(de).any() or np.std(de)==0: continue
 seen.add(key); records.append(key); eur_dos.append(de); fin_dos.append(df)
 if len(records)%250==0: print('matched',len(records),'vcf rec',nrec,'sec',round(time.time()-t,1),flush=True)
print('done vcf records',nrec,'matched',len(records),'sec',round(time.time()-t,1),flush=True)
E=np.vstack(eur_dos); F=np.vstack(fin_dos)
# Pearson dosage correlations; all variants are biallelic exact allele matches.
Re=np.corrcoef(E); Rf=np.corrcoef(F)
keys=np.array([f'{p}_{r}_{a}' for p,r,a in records])
np.savez_compressed('/app/analysis/data/ld_1000g_IL4R.npz',keys=keys,E=E.astype(np.int8),F=F.astype(np.int8),R_eur=Re,R_fin=Rf,eur_samples=np.array(eur),fin_samples=np.array(fin))
print('saved',E.shape,F.shape,'file bytes',Path('/app/analysis/data/ld_1000g_IL4R.npz').stat().st_size,flush=True)
