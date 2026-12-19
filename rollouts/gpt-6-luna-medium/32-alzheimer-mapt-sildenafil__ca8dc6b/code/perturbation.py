import pandas as pd,numpy as np
d=pd.read_excel('data/raw/GSE254742.xlsx').set_index('Entrez Gene ID')
print('shape',d.shape,'duplicate IDs',d.index.duplicated().sum())
lib=d.sum(axis=0);print('library totals',lib.tolist())
cpm=d.div(lib,axis=1)*1e6
genes={'MAPT':4137,'PDE5A':8654,'APP':351,'SNAP25':6616,'SYT1':6857,'SYP':6855,'TUBB3':10381,'GFAP':2670}
out=[]
for g,i in genes.items():
 if i not in d.index:
  print(g,'missing');continue
 v=cpm.loc[i].to_numpy().reshape(2,6)
 counts=d.loc[i].to_numpy().reshape(2,6)
 print(g,'counts',counts.tolist())
 for j,dose in enumerate([0,10,25,50,75,100]):
  out.append([g,dose,*counts[:,j],*v[:,j],float(np.log2((v[:,j].mean()+0.5)/(v[:,0].mean()+0.5)))])
r=pd.DataFrame(out,columns=['gene','dose_uM','count_1','count_2','CPM_1','CPM_2','log2_ratio_to_vehicle'])
r.to_csv('analysis/tables/254742_dose.csv',index=False)
print(r[r.gene.isin(['MAPT','PDE5A'])].round(3).to_string(index=False))
