import csv, json
from pathlib import Path
import pandas as pd
import numpy as np

ROOT=Path('/app/analysis')
expr_path=ROOT/'data/OmicsExpressionProteinCodingGenesTPMLogp1.csv'
genes=['ESR1','PGR','ERBB2','GATA3','FOXA1','MKI67','RB1','PRMT5','MTAP','CDKN2A','CCNE1','E2F1','KRT5','KRT14','KRT8','KRT18','VIM','AR','CDH1','EPCAM']
with expr_path.open(newline='') as f:
    header=next(csv.reader(f))
colmap={c.split(' (')[0]:c for c in header[1:]}
usecols=[0]+[header.index(colmap[g]) for g in genes if g in colmap]
df=pd.read_csv(expr_path,usecols=usecols)
header[0]=df.columns[0]
df=df.rename(columns={header[0]:'ModelID',**{colmap[g]:g for g in genes if g in colmap}})
model=pd.read_csv(ROOT/'data/DepMap24Q2_Model.csv')
keep=['ModelID','CellLineName','StrippedCellLineName','OncotreeLineage','OncotreePrimaryDisease','OncotreeSubtype','OncotreeCode','LegacyMolecularSubtype','LegacySubSubtype','PatientMolecularSubtype','Sex','PrimaryOrMetastasis']
d=model[keep].merge(df,on='ModelID',how='left')
d.to_csv(ROOT/'tables/model_expression_selected.csv',index=False)
b=d[d.OncotreeLineage.eq('Breast')].copy()
b.to_csv(ROOT/'tables/breast_expression_selected.csv',index=False)
print('all models',len(d),'expression rows',len(df),'breast',len(b),'with ESR1',b.ESR1.notna().sum())
cols=['ModelID','CellLineName','OncotreeSubtype','LegacyMolecularSubtype','ESR1','PGR','ERBB2','GATA3','FOXA1','RB1','PRMT5','MTAP','CDKN2A']
print(b[cols].sort_values('ESR1',ascending=False).to_string(index=False,float_format=lambda x:f'{x:.2f}'))
