import pandas as pd,numpy as np
f='/app/data/raw/GSE321679_Normalised_counts_all_samples.xlsx'
x=pd.ExcelFile(f)
def effect(sheet,drug,ctrl):
 d=pd.read_excel(x,sheet_name=sheet);d.columns=d.columns.str.strip()
 d['ENSEMBL']=d.ENSEMBL.str.split('.').str[0]
 d=d.set_index('ENSEMBL')
 return pd.DataFrame({'symbol':d.SYMBOL,'effect':d[drug].mean(axis=1)-d[ctrl].mean(axis=1),
 'drug_sd':d[drug].std(axis=1),'ctrl_sd':d[ctrl].std(axis=1)}).groupby(level=0).first()
w=effect('K562-WT- DMSO VS Imatinib',['WT-imatinib-1','WT-imatinib-2','WT-imatinib-3'],['WT-DMSO-1','WT-DMSO-2','WT-DMSO-3'])
t=effect('K562-T315I-DMSO VS Imatinib',['T315I-imatinib-1','T315I-imatinib-2','T315I-imatinib-3'],['T315I-DMSO-1','T315I-DMSO-2','T315I-DMSO-3'])
z=w[['symbol','effect']].join(t[['effect']],lsuffix='_WT',rsuffix='_T315I',how='inner').dropna()
z['interaction']=z.effect_WT-z.effect_T315I
print('matched genes',len(z),'effect correlation',round(z.effect_WT.corr(z.effect_T315I),3))
print('median absolute effects WT, T315I',z.effect_WT.abs().median(),z.effect_T315I.abs().median())
print('selected',z[z.symbol.isin(['BCR','ABL1','MYC','STAT5A','STAT5B','CRKL','PIM1','SOCS2','CISH'])].round(3).to_string())
print('largest WT changes',z.loc[z.effect_WT.abs().nlargest(10).index].round(3).to_string())
z.to_csv('/app/analysis/tables/drug_expression.csv')
d=pd.read_excel(x,sheet_name='K562-WT NT VS T');d.columns=d.columns.str.strip()
print('targeting columns',d.columns.tolist())
def target(sheet,prefix):
 d=pd.read_excel(x,sheet_name=sheet);d.columns=d.columns.str.strip()
 d['ENSEMBL']=d.ENSEMBL.str.split('.').str[0]
 d=d.set_index('ENSEMBL')
 return (d[[f'{prefix}-T-{i}' for i in [1,2,3]]].mean(axis=1)-d[[f'{prefix}-NT-{i}' for i in [1,2,3]]].mean(axis=1)).groupby(level=0).first()
a=target('K562-WT NT VS T','WT')
b=target('K562-T315I NT VS T','T315I')
v=pd.concat([z.effect_WT.rename('drug_WT'),a.rename('target_WT'),b.rename('target_T315I')],axis=1).dropna()
print('drug/target matched',len(v),'correlations',v.corr().round(3).to_string())
print('selected target effects',z[['symbol']].join(v)[lambda d:d.symbol.isin(['CISH','SOCS2','PIM1','MYC','STAT5A','ABL1','BCR'])].round(3).to_string())
for sheet,prefix in [('HEK cell BCRABL1 breakpoint','')]:
 d=pd.read_excel(x,sheet_name=sheet)
 print('HEK breakpoint row',d[d.GeneID=='BCRABL1_breakpoint'].to_string(index=False))
