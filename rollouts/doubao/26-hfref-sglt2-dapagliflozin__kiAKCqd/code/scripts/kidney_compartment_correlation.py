import gzip,pandas as pd,numpy as np
from scipy.stats import spearmanr
p='/app/data/raw/gtex/gene_tpm_2017-06-05_v8_kidney_cortex.gct.gz'
genes=['SLC5A2','LRP2','CUBN','SLC34A1','AQP1','SLC12A1','UMOD','SLC12A3','AQP2','GAPDH']
data={}
with gzip.open(p,'rt') as f:
 f.readline(); f.readline(); header=f.readline().rstrip('\n').split('\t'); samples=header[3:]
 for line in f:
  parts=line.rstrip('\n').split('\t')
  if len(parts)<4: continue
  gene=parts[2]
  if gene in genes:
   data[gene]=np.array([float(x) for x in parts[3:]])
df=pd.DataFrame(data,index=samples)
print('shape',df.shape,'missing genes',set(genes)-set(df.columns))
res=[]
for gene in genes:
 if gene=='SLC5A2' or gene not in df: continue
 rho,pv=spearmanr(df.SLC5A2,df[gene])
 res.append({'marker':gene,'spearman_rho':rho,'p_value':pv,'median_marker_tpm':df[gene].median()})
r=pd.DataFrame(res).sort_values('spearman_rho',ascending=False)
r.to_csv('/app/analysis/tables/kidney_slc5a2_compartment_correlations.tsv',sep='\t',index=False)
print(r.to_string(index=False))
print('\nSLC5A2 and markers medians')
print(df.median().to_string())
