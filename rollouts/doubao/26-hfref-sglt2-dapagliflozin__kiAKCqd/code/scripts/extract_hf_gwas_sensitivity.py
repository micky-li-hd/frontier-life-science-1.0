import pysam,pandas as pd,numpy as np,requests
acc='GCST90455657'
base=f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90455001-GCST90456000/{acc}/harmonised'
u=base+f'/{acc}.h.tsv.gz'; idx=f'/app/data/raw/gwas/{acc}.h.tsv.gz.tbi'
f=pysam.TabixFile(u,index=idx)
for name,chrom,start,end in [('SLC5A2_500kb',16,30983002,31990860),('SLC5A2_gene',16,31483002,31490860)]:
 recs=[x.split('\t') for x in f.fetch(str(chrom),start,end)]
 print(name,'n',len(recs),'first ncol',len(recs[0]) if recs else None)
 df=pd.DataFrame(recs)
 df.to_csv(f'/app/data/raw/gwas/{acc}_{name}_raw.tsv',sep='\t',index=False,header=False)
 for c in [1,4,5,6,7]: df[c]=pd.to_numeric(df[c],errors='coerce')
 top=df.loc[df[7].idxmin()]
 print('min p',top[7],'pos',top[1],'beta',top[4],'se',top[5],'EAF',top[6],'fields8+',top[8:].tolist())
 print('p<5e-8',int((df[7]<5e-8).sum()),'p<1e-5',int((df[7]<1e-5).sum()),'bonf',.05/len(df))
 # common variants MAF>=.01 and well-imputed-ish n>100k
 common=df[(df[6]>=.01)&(df[6]<=.99)]
 print('common n',len(common),'min p',common[7].min())
