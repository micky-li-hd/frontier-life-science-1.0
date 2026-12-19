import pandas as pd,numpy as np,glob,os
G='ENSG00000077238'
g=pd.read_csv('/app/analysis/data/finngen_J10_ASTHMA_EXMORE_16_26.8_27.9.tsv',sep='\t')
g=g.rename(columns={'#chrom':'chrom','pos':'position','ref':'g_ref','alt':'g_alt','pval':'g_p','beta':'g_beta','sebeta':'g_se','af_alt':'g_af'})
g['g_rsid']=g.rsids.fillna('').str.split(',').str[0]
for p in glob.glob('/app/analysis/data/eqtl_*_IL4R.parquet.tsv'):
 name=os.path.basename(p).replace('eqtl_','').replace('_IL4R.parquet.tsv','')
 e=pd.read_csv(p,sep='\t',low_memory=False)
 e=e[e.molecular_trait_id.eq(G)|e.gene_id.eq(G)].copy().drop_duplicates('variant')
 e=e.rename(columns={'ref':'e_ref','alt':'e_alt','pvalue':'e_p','beta':'e_beta','se':'e_se','maf':'e_maf','rsid':'e_rsid','ac':'e_ac','an':'e_an'})
 m=e.merge(g,on='position',how='inner',suffixes=('_e','_g'))
 exact=m[(m.e_ref==m.g_ref)&(m.e_alt==m.g_alt)&(m.type=='SNP')&(m.e_se>0)&(m.g_se>0)].copy()
 exact['e_z']=exact.e_beta/exact.e_se;exact['g_z']=exact.g_beta/exact.g_se;exact['e_n']=exact.e_an/2
 out=f'/app/analysis/data/merged_{name}.tsv';exact.to_csv(out,sep='\t',index=False)
 print('\n',name,'e rows',len(e),'exact shared SNP',len(exact))
 print(exact.nsmallest(8,'e_p')[['position','e_rsid','e_beta','e_se','e_p','g_beta','g_se','g_p']].to_string(index=False))
 for rs in ['rs1110470','rs6498011','rs2283563','rs1805010']:
  q=exact[exact.e_rsid.eq(rs)|exact.g_rsid.eq(rs)]
  if len(q):
   r=q.iloc[0];print(rs,'e',r.e_beta,r.e_se,r.e_p,'g',r.g_beta,r.g_se,r.g_p)
