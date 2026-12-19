import pandas as pd, numpy as np, glob, os, json
from scipy import stats
G='ENSG00000077238'
g=pd.read_csv('/app/analysis/data/finngen_J10_ASTHMA_EXMORE_16_26.8_27.9.tsv',sep='\t')
g=g.rename(columns={'#chrom':'chrom','pos':'position','ref':'g_ref','alt':'g_alt','pval':'g_p','beta':'g_beta','sebeta':'g_se','af_alt':'g_af'})
g['g_rsid']=g.rsids.fillna('').str.split(',').str[0]
g['snp']=g.position.astype(str)+'_'+g.g_ref+'_'+g.g_alt
# Exact allele and position matching; no strand flipping or rsid-only matches.
for p in sorted(glob.glob('/app/analysis/data/eqtl_*_IL4R.tsv')):
 name=os.path.basename(p).replace('eqtl_','').replace('_IL4R.tsv','')
 e=pd.read_csv(p,sep='\t',low_memory=False)
 e=e[e.molecular_trait_id.eq(G)].copy()
 e=e.drop_duplicates('variant')
 e=e.rename(columns={'ref':'e_ref','alt':'e_alt','pvalue':'e_p','beta':'e_beta','se':'e_se','maf':'e_maf','rsid':'e_rsid','ac':'e_ac','an':'e_an'})
 m=e.merge(g,on='position',how='inner',suffixes=('_e','_g'))
 exact=m[(m.e_ref==m.g_ref)&(m.e_alt==m.g_alt)].copy()
 snp=exact[(exact.type=='SNP') & (exact.e_se>0) & (exact.g_se>0)].copy()
 snp['e_z']=snp.e_beta/snp.e_se; snp['g_z']=snp.g_beta/snp.g_se
 snp['e_n']=snp.e_an/2
 out=f'/app/analysis/data/merged_{name}.tsv'; snp.to_csv(out,sep='\t',index=False)
 print('\n###',name,'eQTL rows',len(e),'position matches',len(m),'exact allele',len(exact),'SNP analysis',len(snp))
 if len(snp)==0: continue
 for rs in ['rs6498011','rs2283563','rs1805010','rs144651842','rs3024560']:
  q=snp[(snp.e_rsid==rs)|(snp.g_rsid==rs)]
  if len(q):
   r=q.iloc[0]
   print(rs,'pos',r.position,'alleles',r.e_ref,r.e_alt,'eQTL b/se/p',round(r.e_beta,4),round(r.e_se,4),f'{r.e_p:.3g}','GWAS b/se/p',round(r.g_beta,4),round(r.g_se,4),f'{r.g_p:.3g}')
 print('top shared eQTL:')
 print(snp.nsmallest(5,'e_p')[['position','e_rsid','e_alt','e_p','e_beta','e_se','g_p','g_beta','g_se']].to_string(index=False))
 print('top shared GWAS:')
 print(snp.nsmallest(5,'g_p')[['position','e_rsid','e_alt','e_p','e_beta','e_se','g_p','g_beta','g_se']].to_string(index=False))
