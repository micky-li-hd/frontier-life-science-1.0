import sys,os,glob
sys.path.insert(0,'/app/analysis/scripts')
from coloc_analysis import coloc
import pandas as pd,numpy as np
from scipy.stats import norm
G='ENSG00000077238'
g=pd.read_csv('/app/analysis/data/GCST90399686_asthma_16_26.8_27.9.tsv',sep='\t')
g=g[(g.is_strand_flip=='no')&(g.is_diff_AF_gnomAD=='no')].copy()
g=g.rename(columns={'base_pair_location':'position','other_allele':'g_ref','effect_allele':'g_alt','beta':'g_beta','standard_error':'g_se','p_value':'g_p','effect_allele_frequency':'g_af','rsid':'g_rsid'})
g['g_n']=g.N_case+g.N_ctrl;g['g_s']=g.N_case/g.g_n
windows=[(27000000,27700000,'tested_region'),(27213462,27465558,'gene_pm250kb'),(27330000,27375000,'common_asthma_isoform_window'),(27340000,27365000,'isoform_lead_25kb'),(27200000,27330000,'total_eqtl_lead_side'),(27330000,27350000,'common_80kb')]

def merge(e):
 e=e.drop_duplicates('variant').copy().rename(columns={'ref':'e_ref','alt':'e_alt','pvalue':'e_p','beta':'e_beta','se':'e_se','rsid':'e_rsid'})
 m=e.merge(g,on='position',how='inner',suffixes=('_e','_g'))
 return m[(m.e_ref==m.g_ref)&(m.e_alt==m.g_alt)&(m.type=='SNP')&(m.e_se>0)&(m.g_se>0)].copy()

def wald(r):
 theta=r.g_beta/r.e_beta;se=np.sqrt((r.g_se/r.e_beta)**2+(r.g_beta*r.e_se/r.e_beta**2)**2)
 return theta,se,2*norm.sf(abs(theta/se))
# MR targeted instruments
mr=[]
for label,path,rs in [
 ('GTEx_blood_total','/app/analysis/data/eqtl_GTEx_v10_blood_QTD000356_IL4R.parquet.tsv','rs8060025'),
 ('OneK1K_Tcm','/app/analysis/data/eqtl_OneK1K_CD4_Tcm_naive_helper_QTD000891_IL4R.parquet.tsv','rs1110470'),
 ('GTEx_blood_txrev_ENST563787','/app/analysis/data/sqtl_GTEx_blood_txrev_QTD000359.tsv','rs2074572'),
 ('GTEx_blood_txrev_ENST563787_proxy','/app/analysis/data/sqtl_GTEx_blood_txrev_QTD000359.tsv','rs3024575')]:
 e=pd.read_csv(path,sep='\t')
 if 'molecular_trait_id' in e and '563787' in label:e=e[e.molecular_trait_id.str.contains('ENST00000563787')]
 m=merge(e);q=m[m.e_rsid.eq(rs)]
 print('\nMR',label,rs,'n merged',len(m))
 if len(q):
  r=q.iloc[0];theta,se,p=wald(r)
  row={'dataset':label,'rsid':rs,'position':int(r.position),'e_beta':r.e_beta,'e_se':r.e_se,'e_p':r.e_p,'g_beta':r.g_beta,'g_se':r.g_se,'g_p':r.g_p,'theta':theta,'se':se,'ci_low':theta-1.96*se,'ci_high':theta+1.96*se,'p':p,'F':(r.e_beta/r.e_se)**2,'N_case':int(r.N_case),'N_ctrl':int(r.N_ctrl)}
  mr.append(row);print(row)
pd.DataFrame(mr).to_csv('/app/analysis/results/mr_gcst90399686_targeted.tsv',sep='\t',index=False)
# Coloc total eQTL datasets and all splicing traits
allres=[]
eqtls={
 'GTEx_blood_total':'/app/analysis/data/eqtl_GTEx_v10_blood_QTD000356_IL4R.parquet.tsv',
 'OneK1K_Tcm':'/app/analysis/data/eqtl_OneK1K_CD4_Tcm_naive_helper_QTD000891_IL4R.parquet.tsv',
 'OneK1K_TEM':'/app/analysis/data/eqtl_OneK1K_CD4_TEM_QTD000892_IL4R.parquet.tsv',
 'Schmiedel_Th2':'/app/analysis/data/eqtl_Schmiedel_Th2_memory_QTD000454_IL4R.r8.parquet.tsv',
}
for label,path in eqtls.items():
 e=pd.read_csv(path,sep='\t')
 if 'gene_id' in e:e=e[(e.molecular_trait_id==G)|(e.gene_id==G)]
 m=merge(e)
 for start,end,w in windows:
  d=m[(m.position>=start)&(m.position<=end)].drop_duplicates('position')
  if len(d)<30:continue
  r=coloc(d.e_beta,d.e_se,d.g_beta,d.g_se);i=r.pop('top_shared_index');rr=d.iloc[i]
  r.update({'dataset':label,'trait':'IL4R_total','window':w,'nsnps':len(d),'top_rsid':rr.e_rsid,'top_position':int(rr.position),'top_e_p':rr.e_p,'top_g_p':rr.g_p})
  allres.append(r)
for path in glob.glob('/app/analysis/data/sqtl_*.tsv'):
 method=os.path.basename(path).replace('sqtl_','').replace('.tsv','');eall=pd.read_csv(path,sep='\t')
 if eall.empty:continue
 for trait,e in eall.groupby('molecular_trait_id'):
  m=merge(e)
  for start,end,w in windows:
   d=m[(m.position>=start)&(m.position<=end)].drop_duplicates('position')
   if len(d)<30:continue
   r=coloc(d.e_beta,d.e_se,d.g_beta,d.g_se);i=r.pop('top_shared_index');rr=d.iloc[i]
   r.update({'dataset':method,'trait':trait,'window':w,'nsnps':len(d),'top_rsid':rr.e_rsid,'top_position':int(rr.position),'top_e_p':rr.e_p,'top_g_p':rr.g_p})
   allres.append(r)
res=pd.DataFrame(allres);res.to_csv('/app/analysis/results/coloc_gcst90399686_all.tsv',sep='\t',index=False)
print('\nTOP COLOC by PPH4')
cols=['dataset','trait','window','nsnps','PP.H3','PP.H4','top_rsid','top_position','top_e_p','top_g_p']
print(res.sort_values('PP.H4',ascending=False)[cols].head(35).to_string(index=False,float_format=lambda x:f'{x:.3g}'))
