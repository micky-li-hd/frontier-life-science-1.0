import pandas as pd,numpy as np
from scipy import stats
x=pd.read_csv('analysis/tables/ccle.csv',index_col=0)
x=x[x.index.str.endswith('_BREAST')].copy()
print('breast',len(x),'with auc',x.auc.notna().sum())
x=x.dropna(subset=['auc','ERBB2_rna_seq_mrna'])
print('complete',len(x))
for g in ['ERBB2','EGFR','GRB7','STARD3']:
 y=x.dropna(subset=[g+'_rna_seq_mrna'])
 print(g,'RNA vs AUC',len(y),stats.spearmanr(y[g+'_rna_seq_mrna'],y.auc))
 y=x.dropna(subset=[g+'_cna'])
 print(g,'CNA group',y.groupby(g+'_cna').auc.agg(['count','median']).to_dict())
y=x.dropna(subset=['ERBB2_cna'])
a=y[y.ERBB2_cna==2].auc;b=y[y.ERBB2_cna==0].auc
print('ERBB2 high vs neutral',len(a),len(b),'medians',a.median(),b.median(),'MW two-sided',stats.mannwhitneyu(a,b))
print(x[['auc','ERBB2_rna_seq_mrna','ERBB2_cna']].sort_values('auc').round(3).to_string())
