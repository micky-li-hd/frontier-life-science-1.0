import pandas as pd,numpy as np
p=pd.read_excel('/app/data/raw/proteins.xlsx',header=1)
d=pd.read_excel('/app/data/raw/Screen20198_HMSL10023_kinomescan.xls',sheet_name='Data')
d['id']='HMSL'+d.Protein.astype(str)
z=d.merge(p,left_on='id',right_on='PP_LINCS_ID',how='left')
print('rows',len(z),'mapped',z.PP_Name.notna().sum(),'Kd numeric',z.Kd.notna().sum())
print(z[z.PP_Gene_Symbol.isin(['ABL1','ABL2','KIT','PDGFRB'])][['PP_Name','Kd']].to_string(index=False))
print('tightest',z.dropna(subset=['Kd']).sort_values('Kd')[['PP_Name','Kd']].head(35).to_string(index=False))
print('missing numeric distribution',z.Kd.describe())
z[['Protein','PP_Name','PP_Gene_Symbol','PP_Mutation','PP_Phosphorylation_State','Kd']].to_csv('/app/analysis/tables/kinase.csv',index=False)
u=z[z.PP_Gene_Symbol.notna() & z.PP_Mutation.isna() & z.PP_Phosphorylation_State.isna()]
g=u.groupby('PP_Gene_Symbol').Kd.min()
print('unannotated mutation/phosphorylation rows',len(u),'unique genes',len(g),'numeric genes',g.notna().sum())
for t in [1,10,100,1000]:
 print('Kd <=',t,'nM',int((g<=t).sum()),'of',len(g))
print('genes <=100',g[g<=100].sort_values().to_string())
print('fusion name matches',z.PP_Name.astype(str).str.contains('BCR.?ABL',case=False,regex=True).sum())
