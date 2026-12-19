from pathlib import Path
import csv,json,re
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
ROOT=Path('/app/analysis'); DATA=ROOT/'data'; TAB=ROOT/'tables'; RES=ROOT/'results'
m=pd.read_csv(RES/'geo_MCF7_RBKO_vs_WT.csv'); t=pd.read_csv(RES/'geo_T47D_RBKO_vs_WT.csv')
z=m.merge(t,on='gene',suffixes=('_MCF7','_T47D'))
sel=z[(z.q_BH_MCF7<.1)&(z.q_BH_T47D<.1)&(np.sign(z.log2FC_MCF7)==np.sign(z.log2FC_T47D))].copy()
sel['direction']=np.where(sel.log2FC_MCF7>0,'up_in_RBKO','down_in_RBKO')
sel['mean_log2FC']=(sel.log2FC_MCF7+sel.log2FC_T47D)/2
sel.to_csv(RES/'rbko_concordant_signature_genes.csv',index=False)
up=sel.loc[sel.direction=='up_in_RBKO','gene'].tolist(); down=sel.loc[sel.direction=='down_in_RBKO','gene'].tolist()
print('signature genes',len(sel),'up',len(up),'down',len(down))
with (DATA/'OmicsExpressionProteinCodingGenesTPMLogp1.csv').open(newline='') as f: header=next(csv.reader(f))
g2c={c.split(' (')[0]:c for c in header[1:]}
use_genes=[g for g in up+down if g in g2c]
cols=[g2c[g] for g in use_genes]
df=pd.read_csv(DATA/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=[0]+[header.index(c) for c in cols])
df=df.rename(columns={df.columns[0]:'ModelID',**{g2c[g]:g for g in use_genes}})
b=pd.read_csv(TAB/'depmap_breast_integrated_final.csv')
breast_ids=set(b.ModelID)
# z-score using breast tumor models with expression, independent of dependency availability.
br=df[df.ModelID.isin(breast_ids)].copy()
for g in use_genes:
    mu=br[g].mean(); sd=br[g].std(ddof=0)
    df[g]=(df[g]-mu)/sd if sd>0 else np.nan
up_use=[g for g in up if g in use_genes]; down_use=[g for g in down if g in use_genes]
df['RB_loss_score']=df[up_use].mean(axis=1,skipna=True)-df[down_use].mean(axis=1,skipna=True)
df['RB_score_n_up']=df[up_use].notna().sum(axis=1); df['RB_score_n_down']=df[down_use].notna().sum(axis=1)
out=df[['ModelID','RB_loss_score','RB_score_n_up','RB_score_n_down']]
out.to_csv(TAB/'depmap_rb_loss_signature_scores.csv',index=False)
b=b.merge(out,on='ModelID',how='left')
b.to_csv(TAB/'depmap_breast_final_with_rbscore.csv',index=False)
# Validation against strict RB1 loss and RB1 expression.
v=b[b.RB_loss_score.notna()]
loss=v[v.RB1_strict_loss]; intact=v[~v.RB1_strict_loss]
print('validation strict loss n',len(loss),'intact',len(intact),'score means',loss.RB_loss_score.mean(),intact.RB_loss_score.mean())
if len(loss)>=2:
 print('MW',stats.mannwhitneyu(loss.RB_loss_score,intact.RB_loss_score,alternative='two-sided'))
 print(loss[['CellLineName','ESR1','RB1','RB1_cn_min','RB_loss_score']].to_string(index=False))
rho,p=stats.spearmanr(v.RB1,v.RB_loss_score)
print('RB1 expression vs score Spearman',rho,p)
# Association with CRISPR dependency and drug.
for label,data in [('all_breast',b[b.PRMT5_Effect.notna()&b.RB_loss_score.notna()]),('ERpos',b[(b.ESR1>=3)&b.PRMT5_Effect.notna()&b.RB_loss_score.notna()])]:
 if len(data)>=5:
  rho,p=stats.spearmanr(data.RB_loss_score,data.PRMT5_Effect)
  print('PRMT5 effect vs RBscore',label,'n',len(data),'rho',rho,'p',p)
for label,data in [('all_breast',b[b.PRISM_LFC.notna()&b.RB_loss_score.notna()]),('ERpos',b[(b.ESR1>=3)&b.PRISM_LFC.notna()&b.RB_loss_score.notna()])]:
 if len(data)>=5:
  rho,p=stats.spearmanr(data.RB_loss_score,data.PRISM_LFC)
  print('PRISM vs RBscore',label,'n',len(data),'rho',rho,'p',p)
models=[
 ('effect_all_additive','PRMT5_Effect ~ ESR1 + RB_loss_score',b[b.PRMT5_Effect.notna()&b.RB_loss_score.notna()]),
 ('effect_all_interaction','PRMT5_Effect ~ ESR1 * RB_loss_score',b[b.PRMT5_Effect.notna()&b.RB_loss_score.notna()]),
 ('effect_ERpos','PRMT5_Effect ~ RB_loss_score',b[(b.ESR1>=3)&b.PRMT5_Effect.notna()&b.RB_loss_score.notna()]),
 ('effect_all_adjusted','PRMT5_Effect ~ ESR1 + RB_loss_score + MTAP_low + MKI67',b[b.PRMT5_Effect.notna()&b.RB_loss_score.notna()]),
 ('prism_all_interaction','PRISM_LFC ~ ESR1 * RB_loss_score',b[b.PRISM_LFC.notna()&b.RB_loss_score.notna()]),
 ('prism_ERpos','PRISM_LFC ~ RB_loss_score',b[(b.ESR1>=3)&b.PRISM_LFC.notna()&b.RB_loss_score.notna()]),
]
summary={'n_signature':len(sel),'n_up':len(up),'n_down':len(down),'validation_loss_n':len(loss),'validation_intact_n':len(intact),'loss_score_mean':loss.RB_loss_score.mean(),'intact_score_mean':intact.RB_loss_score.mean(),'rb1_expression_score_rho':rho if False else None}
for name,formula,data in models:
 if len(data)<6: continue
 mm=smf.ols(formula,data).fit(cov_type='HC3')
 tab=pd.DataFrame({'coef':mm.params,'se':mm.bse,'p':mm.pvalues,'ci_low':mm.conf_int()[0],'ci_high':mm.conf_int()[1]})
 tab.to_csv(RES/f'rbscore_model_{name}.csv')
 print('\nMODEL',name,'n',len(data),'R2',mm.rsquared); print(tab.to_string())
 summary[name]={'n':len(data),'r2':mm.rsquared,'terms':tab.reset_index().rename(columns={'index':'term'}).to_dict('records')}
(RES/'rbscore_summary.json').write_text(json.dumps(summary,indent=2,default=float))
