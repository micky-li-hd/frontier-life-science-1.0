import pandas as pd, gzip, json
p='/app/data/raw/gtex/GTEx_v8_gene_median_tpm.gct.gz'
df=pd.read_csv(p,sep='\t',skiprows=2)
for gene in ['SLC5A2','SLC5A1','NPPA','NPPB','MYH6','MYH7','ACTA1','GAPDH']:
 r=df[df.Description==gene]
 if len(r)==0: print(gene,'NOT FOUND'); continue
 vals=r.iloc[0,2:].astype(float).sort_values(ascending=False)
 print('\nGENE',gene,'n_tissues',len(vals))
 for tissue,v in vals.head(12).items(): print(f'{tissue}\t{v:.6g}')
 for tissue in ['Heart - Atrial Appendage','Heart - Left Ventricle','Kidney - Cortex','Kidney - Medulla']:
  print('SELECT',gene,tissue,f'{vals.get(tissue,float("nan")):.6g}','rank',list(vals.index).index(tissue)+1)
 attrs=pd.read_csv('/app/data/raw/gtex/GTEx_v8_SampleAttributesDS.txt',sep='\t',low_memory=False)
print('\nSample counts by SMTSD for selected tissues:')
attrs=pd.read_csv('/app/data/raw/gtex/GTEx_v8_SampleAttributesDS.txt',sep='\t',low_memory=False)
print(attrs[attrs.SMTSD.isin(['Heart - Atrial Appendage','Heart - Left Ventricle','Kidney - Cortex','Kidney - Medulla'])].groupby('SMTSD').size().to_string())
# export all target rows long
rows=[]
for gene in ['SLC5A2','SLC5A1']:
 r=df[df.Description==gene].iloc[0]
 for tissue,v in r.iloc[2:].items(): rows.append({'gene':gene,'tissue':tissue,'median_tpm':float(v)})
pd.DataFrame(rows).to_csv('/app/analysis/tables/gtex_slc5a1_slc5a2_by_tissue.tsv',sep='\t',index=False)
