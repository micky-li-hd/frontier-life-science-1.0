import pandas as pd
g=pd.read_csv('/app/data/raw/gtex.gct.gz',sep='\t',skiprows=2)
for gene in ['ACLY','SLC27A2','ACSS2','HMGCR','LDLR']:
 x=g[g.Description==gene].iloc[0,2:].astype(float)
 print(gene,'median',round(x.median(),3),'selected',x.reindex(['Liver','Artery - Coronary','Artery - Aorta','Muscle - Skeletal','Whole Blood']).round(3).to_dict())
