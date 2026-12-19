import requests,json,pandas as pd,numpy as np
from pathlib import Path
from scipy import stats
b='https://www.cbioportal.org/api'; p='ccle_broad_2019'; root=Path('data/raw')
def get(url,f,params=None):
 path=root/f
 if not path.exists():
  r=requests.get(b+url,params=params,timeout=50);r.raise_for_status();path.write_text(r.text)
 return json.loads(path.read_text())
samples=pd.DataFrame(get('/studies/'+p+'/samples','ccle_samples.json',{'pageSize':10000})).set_index('sampleId')
print('sample cols',samples.columns.tolist())
auc=pd.DataFrame(json.load(open('data/raw/Lapatinib_auc.json'))).set_index('sampleId')['value']
print('auc',auc.describe().to_dict())
d={'auc':pd.to_numeric(auc)}
for gene,id in [('ERBB2',2064),('EGFR',1956),('GRB7',2886),('STARD3',10948)]:
 for prof in ['rna_seq_mrna','cna']:
  rows=get('/molecular-profiles/'+p+'_'+prof+'/molecular-data',f'ccle_{prof}_{id}.json',{'entrezGeneId':id,'sampleListId':p+'_all','pageSize':10000})
  d[gene+'_'+prof]=pd.DataFrame(rows).set_index('sampleId')['value']
df=pd.DataFrame(d).join(samples)
df.to_csv('analysis/tables/ccle.csv')
print('metadata example',samples.head(2).to_string()[:1100])
print('metadata counts',[(c,samples[c].nunique()) for c in samples])
