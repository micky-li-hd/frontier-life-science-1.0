import sys,glob,os,json
sys.path.insert(0,'/app/analysis/scripts')
from coloc_analysis import coloc
import pandas as pd,numpy as np
from scipy.stats import norm
from scipy.special import logsumexp

def wald(g_beta,g_se,e_beta,e_se):
 theta=g_beta/e_beta
 se=np.sqrt((g_se/e_beta)**2+(g_beta*e_se/e_beta**2)**2)
 z=theta/se
 return {'theta_logOR_per_eQTL_unit':theta,'se':se,'ci_low':theta-1.96*se,'ci_high':theta+1.96*se,
         'z':z,'p':2*norm.sf(abs(z)),'F_eQTL':(e_beta/e_se)**2}
rows=[]
for p in sorted(glob.glob('/app/analysis/data/merged_*.tsv')):
 name=os.path.basename(p).replace('merged_','').replace('.tsv','')
 d=pd.read_csv(p,sep='\t',low_memory=False)
 q=d[d.e_rsid.eq('rs6498011')|d.g_rsid.eq('rs6498011')]
 if len(q)!=1: continue
 r=q.iloc[0]
 res={'dataset':name,'rsid':'rs6498011','position':int(r.position),'e_beta':r.e_beta,'e_se':r.e_se,'e_p':r.e_p,'g_beta':r.g_beta,'g_se':r.g_se,'g_p':r.g_p}
 res.update(wald(r.g_beta,r.g_se,r.e_beta,r.e_se)); rows.append(res)
mr=pd.DataFrame(rows);mr.to_csv('/app/analysis/results/mr_rs6498011.tsv',sep='\t',index=False)
print('MR rs6498011')
print(mr[['dataset','e_p','g_p','theta_logOR_per_eQTL_unit','se','ci_low','ci_high','p','F_eQTL']].to_string(index=False,float_format=lambda x:f'{x:.4g}'))

conditional_files={
 'all_forward_selected':'/app/analysis/results/finngen_conditional_on_selected.tsv',
 'rs2283563':'/app/analysis/results/finngen_conditional_rs2283563.tsv',
 'rs2283563_rs4787427':'/app/analysis/results/finngen_conditional_rs2283563_rs4787427.tsv',
}
windows=[(27000000,27700000,'tested_region'),(27213462,27465558,'IL4R_TSS_pm250kb'),(27200000,27330000,'eQTL_lead_side'),(27270000,27350000,'mixed_80kb'),(27270000,27330000,'eQTL_lead_60kb')]
out=[]
for cond_label,path in conditional_files.items():
 c=pd.read_csv(path,sep='\t')
 af=np.clip(c.g_af.to_numpy(float),.01,.99); sd=np.sqrt(2*af*(1-af))
 c['g_beta_cond_raw']=c.g_beta_cond_std/sd;c['g_se_cond_raw']=c.g_se_cond_std/sd
 c['e_rsid']=c.e_rsid.fillna(c.g_rsid)
 q=c[c.e_rsid.eq('rs6498011')]
 for _,r in q.iterrows():
  if np.isfinite(r.g_beta_cond_raw):
   res=wald(r.g_beta_cond_raw,r.g_se_cond_raw,r.e_beta,r.e_se)
   print('CONDITIONAL_MR',cond_label,'p_cond',r.g_p_cond,'theta',res)
 m=c.copy()
 for start,end,label in windows:
  d=m[(m.position>=start)&(m.position<=end)&np.isfinite(m.g_beta_cond_raw)&np.isfinite(m.g_se_cond_raw)].drop_duplicates('position')
  if len(d)<20: continue
  r=coloc(d.e_beta,d.e_se,d.g_beta_cond_raw,d.g_se_cond_raw)
  i=r.pop('top_shared_index'); rr=d.iloc[i]
  r.update({'conditioning':cond_label,'window':label,'start':start,'end':end,'nsnps':len(d),'top_rsid':rr.e_rsid,
            'top_position':int(rr.position),'top_g_p_cond':rr.g_p_cond})
  out.append(r)
  print('COND_COLOC',cond_label,label,'n',len(d),{k:round(v,5) for k,v in r.items() if k.startswith('PP')},'top',r['top_rsid'],r['top_position'])
 pd.DataFrame(out).to_csv('/app/analysis/results/coloc_blood_conditioned.tsv',sep='\t',index=False)
