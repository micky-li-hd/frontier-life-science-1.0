import requests,pandas as pd,collections
d=pd.read_csv('/app/analysis/gtex.gct',sep='\t',skiprows=2)
t=d[d.Description.isin(['SLC5A2','SLC5A1'])].set_index('Description').drop(columns='Name')
for tissue in ['Kidney - Cortex','Kidney - Medulla','Heart - Left Ventricle','Heart - Atrial Appendage','Small Intestine - Terminal Ileum','Liver','Lung']:
 print(tissue,t[tissue].to_dict())
u='https://rest.ensembl.org/overlap/region/human/16:31483002-31490860'
j=requests.get(u,params={'feature':'variation','content-type':'application/json'},timeout=30).json()
print('regional variant records',len(j),collections.Counter(x.get('consequence_type') for x in j))
for rs in ['rs3813008','rs9934336']:
 try:
  q=requests.get('https://rest.ensembl.org/variation/human/'+rs,params={'content-type':'application/json','pops':'1'},timeout=20).json()
  print(rs,'class',q.get('var_class'),'MAF',q.get('MAF'),'ancestral',q.get('ancestral_allele'), 'mappings',[(m.get('seq_region_name'),m.get('start'),m.get('allele_string')) for m in q.get('mappings',[]) if m.get('assembly_name')=='GRCh38'][:2])
 except Exception as e: print(rs,str(e)[:100])
