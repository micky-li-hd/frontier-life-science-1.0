import requests,concurrent.futures,json,os
import pandas as pd,numpy as np
from scipy import stats
base='https://www.cbioportal.org/api'
out='/app/data/raw/'
def fetch(name,path):
 f=out+name+'.json'
 if os.path.exists(f): return json.load(open(f))
 for i in range(3):
  try:
   r=requests.get(base+path,timeout=35);r.raise_for_status(); j=r.json();json.dump(j,open(f,'w'));return j
  except Exception as e: print(name,e,flush=True)
 raise RuntimeError(name)
mut=fetch('BRAF_mut','/molecular-profiles/skcm_tcga_mutations/mutations?sampleListId=skcm_tcga_sequenced&entrezGeneId=673')
ids=fetch('sequenced','/sample-lists/skcm_tcga_sequenced')
print('sample list keys',ids.keys(),flush=True)
genes={'DUSP6':1848,'SPRY2':10253,'ETV4':2118,'ETV5':2119,'FOS':2353,'DUSP4':1846,'RPLP0':6175,'GAPDH':2597,'BRAF':673}
def expr(item):
 g,n=item
 return g,fetch('expr_'+g,f'/molecular-profiles/skcm_tcga_rna_seq_v2_mrna/molecular-data?sampleListId=skcm_tcga_rna_seq_v2_mrna&entrezGeneId={n}')
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex: es=dict(ex.map(expr,genes.items()))
m=pd.DataFrame(mut)
print('mutation rows',len(m),'changes',m.proteinChange.value_counts().head(20).to_dict())
seq=set(ids['sampleIds'])
v=set(m.loc[m.proteinChange=='V600E','sampleId'])
other=set(m.sampleId)-v
d=pd.DataFrame({g:pd.Series({x['sampleId']:x['value'] for x in rows}) for g,rows in es.items()})
d=d.loc[d.index.isin(seq)].copy()
d['group']=['V600E' if s in v else 'other BRAF' if s in other else 'no BRAF call' for s in d.index]
print('sequenced',len(seq),'expression overlap',len(d),'groups',d.group.value_counts().to_dict())
d.to_csv('/app/analysis/tables/tcga_join.csv')
for g in genes:
 a=np.log2(1+d.loc[d.group=='V600E',g].dropna().values)
 b=np.log2(1+d.loc[d.group=='no BRAF call',g].dropna().values)
 print(g,'n',len(a),len(b),'median log2(1+x)',round(np.median(a),3),round(np.median(b),3),'MW p',stats.mannwhitneyu(a,b).pvalue)
