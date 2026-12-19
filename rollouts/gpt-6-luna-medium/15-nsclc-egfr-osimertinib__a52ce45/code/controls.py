import pandas as pd,numpy as np
from scipy import stats
p='/app/data/raw/'
meta=pd.read_csv('/app/analysis/tables/drug_join.csv').iloc[:,:6]
d=pd.read_excel(p+'gdsc.xlsx',usecols=['SANGER_MODEL_ID','DRUG_NAME','LN_IC50','AUC'])
d=d[d.DRUG_NAME.isin(['Osimertinib','Camptothecin','Gefitinib','Afatinib','Erlotinib'])]
d=d.rename(columns={'SANGER_MODEL_ID':'model_id'}).merge(meta,on='model_id')
for drug,g in d[d.cancer_type_detail.eq('Lung Adenocarcinoma')].groupby('DRUG_NAME'):
 g=g.groupby(['model_id','group'],dropna=False).LN_IC50.mean().reset_index()
 a=g[g.group.isin(['L858R','E746_A750del'])].LN_IC50
 b=g[g.group.eq('no_EGFR_call')].LN_IC50
 if len(a) and len(b): print(drug,len(a),len(b),'median',round(a.median(),4),round(b.median(),4),'MW p',stats.mannwhitneyu(a,b).pvalue)
mu=pd.read_csv(p+'mutations.zip',compression='zip')
j=pd.read_csv('/app/analysis/tables/fitness_join.csv')
ids=j[j.cancer_type_detail.eq('Lung Adenocarcinoma') & j.group.isin(['L858R','E746_A750del'])].model_id
print('EGFR calls in screened mutant adenocarcinoma')
print(mu[mu.model_id.isin(ids)&mu.gene_symbol.eq('EGFR')][['model_id','protein_mutation']].to_string(index=False))
print('EGFR calls in drug mutant adenocarcinoma')
ids=meta[meta.cancer_type_detail.eq('Lung Adenocarcinoma') & meta.group.isin(['L858R','E746_A750del'])].model_id
print(mu[mu.model_id.isin(ids)&mu.gene_symbol.eq('EGFR')][['model_id','protein_mutation']].to_string(index=False))
