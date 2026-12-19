import requests, pandas as pd, numpy as np
from scipy import stats
from pathlib import Path
p='brca_tcga_pan_can_atlas_2018'
base='https://www.cbioportal.org/api'
out=Path('data/raw')
genes={'ERBB2':2064,'GRB7':2886,'STARD3':10948,'EGFR':1956}
def fetch(profile,g):
 f=out/f'{profile}_{g}.json'
 if not f.exists():
  r=requests.get(f'{base}/molecular-profiles/{p}_{profile}/molecular-data',params={'entrezGeneId':g,'sampleListId':p+'_all','pageSize':100000},timeout=120)
  r.raise_for_status();f.write_text(r.text)
 return pd.DataFrame(__import__('json').loads(f.read_text())).set_index('sampleId')['value']
d={}
for name,g in genes.items():
 for prof in ['gistic','log2CNA','rna_seq_v2_mrna']:
  try: d[name+'_'+prof]=fetch(prof,g)
  except Exception as e: print(name,prof,e)
d['ERBB2_rppa']=fetch('rppa',2064)
df=pd.DataFrame(d);df.to_csv('analysis/tables/tcga.csv')
print('shape',df.shape,'counts',df.count().to_dict())
for name in genes:
 a=df[[name+'_gistic',name+'_rna_seq_v2_mrna']].dropna()
 print(name,'spearman',stats.spearmanr(a.iloc[:,0],a.iloc[:,1]),'RNA median by CNA',a.groupby(a.columns[0])[a.columns[1]].agg(['count','median']).to_dict())
a=df[['ERBB2_gistic','ERBB2_rna_seq_v2_mrna','ERBB2_rppa']].dropna()
print('protein n',len(a),'RNA/protein',stats.spearmanr(a.iloc[:,1],a.iloc[:,2]),'protein by CNA',a.groupby(a.columns[0])[a.columns[2]].agg(['count','median']).to_dict())
print('continuous CNA RNA',stats.spearmanr(*df[['ERBB2_log2CNA','ERBB2_rna_seq_v2_mrna']].dropna().T.values))
