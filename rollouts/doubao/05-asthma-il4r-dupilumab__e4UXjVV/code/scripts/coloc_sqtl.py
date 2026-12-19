import sys,glob,os
sys.path.insert(0,'/app/analysis/scripts')
from coloc_analysis import coloc
import pandas as pd,numpy as np
G='ENSG00000077238'
g=pd.read_csv('/app/analysis/data/finngen_J10_ASTHMA_EXMORE_16_26.8_27.9.tsv',sep='\t')
g=g.rename(columns={'#chrom':'chrom','pos':'position','ref':'g_ref','alt':'g_alt','pval':'g_p','beta':'g_beta','sebeta':'g_se','af_alt':'g_af'})
g['g_rsid']=g.rsids.fillna('').str.split(',').str[0]
windows=[(27000000,27700000,'tested_region'),(27213462,27465558,'gene_pm250kb'),(27330000,27375000,'common_asthma_isoform_window'),(27340000,27365000,'isoform_lead_25kb')]
allres=[]
for path in glob.glob('/app/analysis/data/sqtl_*.tsv'):
 method=os.path.basename(path).replace('sqtl_','').replace('.tsv','')
 eall=pd.read_csv(path,sep='\t',low_memory=False)
 if eall.empty: continue
 for trait,e0 in eall.groupby('molecular_trait_id'):
  e0=e0.drop_duplicates('variant').copy()
  e0=e0.rename(columns={'ref':'e_ref','alt':'e_alt','pvalue':'e_p','beta':'e_beta','se':'e_se','rsid':'e_rsid'})
  m=e0.merge(g,on='position',how='inner',suffixes=('_e','_g'))
  m=m[(m.e_ref==m.g_ref)&(m.e_alt==m.g_alt)&(m.type=='SNP')&(m.e_se>0)&(m.g_se>0)]
  for start,end,wlabel in windows:
   d=m[(m.position>=start)&(m.position<=end)].drop_duplicates('position')
   if len(d)<30: continue
   r=coloc(d.e_beta,d.e_se,d.g_beta,d.g_se)
   i=r.pop('top_shared_index');rr=d.iloc[i]
   top_e=d.loc[d.e_p.idxmin()];top_g=d.loc[d.g_p.idxmin()]
   r.update({'method_dataset':method,'trait':trait,'window':wlabel,'start':start,'end':end,'nsnps':len(d),
             'top_shared_rsid':rr.e_rsid,'top_shared_position':int(rr.position),'top_shared_e_p':rr.e_p,'top_shared_g_p':rr.g_p,
             'min_e_p':top_e.e_p,'top_e_rsid':top_e.e_rsid,'top_e_position':int(top_e.position),
             'min_g_p':top_g.g_p,'top_g_rsid':top_g.g_rsid})
   allres.append(r)
res=pd.DataFrame(allres)
if len(res):
 res.to_csv('/app/analysis/results/coloc_sqtl_all.tsv',sep='\t',index=False)
 print('tests',len(res),'traits',res.trait.nunique())
 best=res.sort_values('PP.H4',ascending=False).groupby('trait',as_index=False).head(1)
 cols=['method_dataset','trait','window','nsnps','PP.H3','PP.H4','top_shared_rsid','top_shared_position','top_shared_e_p','top_shared_g_p','min_e_p','top_e_rsid','min_g_p','top_g_rsid']
 print(best.sort_values('PP.H4',ascending=False)[cols].head(30).to_string(index=False,float_format=lambda x:f'{x:.3g}'))
