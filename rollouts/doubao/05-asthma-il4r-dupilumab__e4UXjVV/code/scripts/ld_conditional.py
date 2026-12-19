import numpy as np,pandas as pd,json
from scipy.stats import norm
from pathlib import Path
D=pd.read_csv('/app/analysis/data/merged_GTEx_v10_blood_QTD000356.tsv',sep='\t',low_memory=False)
Z=np.load('/app/analysis/data/ld_1000g_IL4R.npz',allow_pickle=True)
keys=list(Z['keys']); idx={k:i for i,k in enumerate(keys)}
D['ldkey']=D.position.astype(str)+'_'+D.e_ref+'_'+D.e_alt
D['ld_index']=D.ldkey.map(idx)
print('merged',len(D),'with LD',D.ld_index.notna().sum())
# Keep exact LD-matched set, ordered consistently.
d=D[D.ld_index.notna()].drop_duplicates('ldkey').copy().reset_index(drop=True)
# use R subset in d order
ii=d.ld_index.astype(int).to_numpy(); R=Z['R_eur'][np.ix_(ii,ii)]
print('analysis matrix',R.shape,'nonfinite',np.sum(~np.isfinite(R)),'range',np.nanmin(R),np.nanmax(R))
# Ensure diagonal and tiny numerical issues.
R=np.nan_to_num(R,nan=0.0); np.fill_diagonal(R,1.0); R=np.clip(R,-1,1)
rsids=['rs6498011','rs2283563','rs3024560','rs3024556','rs1805010','rs1981551','rs76715626','rs8060798']
for rs in rsids:
 q=d.index[d.e_rsid.eq(rs)|d.g_rsid.eq(rs)].tolist()
 if not q: print(rs,'absent');continue
 i=q[0]
 print('\nLEAD',rs,'pos',d.loc[i,'position'],'g_beta',d.loc[i,'g_beta'],'g_p',d.loc[i,'g_p'],'e_p',d.loc[i,'e_p'])
 for rs2 in rsids:
  q2=d.index[d.e_rsid.eq(rs2)|d.g_rsid.eq(rs2)].tolist()
  if q2:
   j=q2[0]; print(' ',rs2,'r',round(R[i,j],4),'r2',round(R[i,j]**2,4))
# Standardize per-allele effects by sqrt(2*af*(1-af)); common outcome scaling cancels in z.
for prefix,afcol,beta_col,se_col in [('g','g_af','g_beta','g_se'),('e','e_af' if 'e_af' in d else 'maf','e_beta','e_se')]:
 if prefix=='e':
  af=d.e_ac/d.e_an
 else: af=d[afcol]
 af=np.clip(np.asarray(af,float),0.01,0.99)
 sd=np.sqrt(2*af*(1-af))
 d[prefix+'_beta_std']=d[beta_col]*sd
 d[prefix+'_se_std']=d[se_col]*sd

def condition(S,target_mask=None):
 S=list(S); out=d[['position','e_rsid','g_rsid','e_ref','e_alt','g_beta','g_se','g_p','e_beta','e_se','e_p','g_af']].copy()
 out['cond_den']=np.nan;out['g_beta_cond_std']=np.nan;out['g_se_cond_std']=np.nan;out['g_z_cond']=np.nan;out['g_p_cond']=np.nan
 if not S:
  out['g_beta_cond_std']=d.g_beta_std;out['g_se_cond_std']=d.g_se_std
  z=d.g_beta_std/d.g_se_std
  out['g_z_cond']=z;out['g_p_cond']=2*norm.sf(abs(z))
 else:
  A=R[np.ix_(S,S)]; inv=np.linalg.pinv(A,rcond=1e-8)
  bS=d.g_beta_std.to_numpy()[S]
  for j in range(len(d)):
   if j in S: continue
   c=R[j,S]; cA=c@inv; den=1-float(cA@c)
   out.loc[j,'cond_den']=den
   if den<0.02: continue
   num=d.g_beta_std.iloc[j]-float(cA@bS)
   se=d.g_se_std.iloc[j]/np.sqrt(den)
   beta=num/den
   out.loc[j,'g_beta_cond_std']=beta;out.loc[j,'g_se_cond_std']=se
   z=beta/se
   out.loc[j,'g_z_cond']=z;out.loc[j,'g_p_cond']=2*norm.sf(abs(z))
 return out

# Forward selection of approximate independent GWAS signals among LD-matched shared SNPs.
selected=[]; history=[]
for step in range(5):
 c=condition(selected)
 c['rsid']=c.e_rsid.fillna(c.g_rsid)
 test=c[(c.cond_den.isna())|(c.cond_den>=0.05)] if selected else c
 test=test[~test.index.isin(selected)]
 lead=test.loc[test.g_p_cond.idxmin()]
 p=float(lead.g_p_cond); i=int(lead.name)
 print('\nSTEP',step+1,'selected',selected,'next',lead.rsid,'pos',lead.position,'p_cond',p,'beta_cond_std',lead.g_beta_cond_std)
 history.append({'step':step+1,'selected':','.join(map(str,selected)),'index':i,'rsid':lead.rsid,'position':int(lead.position),'p_cond':p})
 if p>5e-8: break
 selected.append(i)
# Final conditioning on all selected.
final=condition(selected)
final.insert(0,'ld_index',ii)
final.to_csv('/app/analysis/results/finngen_conditional_on_selected.tsv',sep='\t',index=False)
pd.DataFrame(history).to_csv('/app/analysis/results/finngen_conditional_selection_history.tsv',sep='\t',index=False)
print('\nSELECTED',[(i,d.loc[i,'e_rsid'],int(d.loc[i,'position'])) for i in selected])
for S in [[selected[0]],selected[:2],selected]:
 if not S: continue
 c=condition(S)
 print('\nCONDITION ON',[d.loc[i,'e_rsid'] for i in S])
 for rs in ['rs6498011','rs2283563','rs3024560','rs3024556','rs1805010','rs76715626']:
  q=d.index[d.e_rsid.eq(rs)|d.g_rsid.eq(rs)].tolist()
  if q:
   j=q[0]; print(rs,'p_cond',c.loc[j,'g_p_cond'],'beta_std',c.loc[j,'g_beta_cond_std'],'den',c.loc[j,'cond_den'])
for label,S in [('rs2283563',[selected[0]]),('rs2283563_rs4787427',selected[:2])]:
 cc=condition(S); cc.insert(0,'ld_index',ii)
 cc.to_csv(f'/app/analysis/results/finngen_conditional_{label}.tsv',sep='\t',index=False)
# Save R with rsid labels for reproducibility.
labels=[str(d.loc[i,'e_rsid']) for i in range(len(d))]
np.savez_compressed('/app/analysis/results/blood_shared_LD_matrix.npz',R=R,positions=d.position.to_numpy(),rsids=np.array(labels),keys=np.array(d.ldkey))
