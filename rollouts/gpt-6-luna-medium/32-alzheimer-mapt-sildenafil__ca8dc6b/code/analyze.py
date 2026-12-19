import gzip,csv,collections,re
import numpy as np,pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
genes=['MAPT','APP','PSEN1','SNCA','RBFOX3','SNAP25','SYT1','SYP','TUBB3','NEFL','NEFM','GFAP','AIF1','OLIG2']
def read(g,plat):
 with gzip.open('data/raw/'+plat+'.gz','rt',errors='replace') as f:
  for l in f:
   if l.startswith('ID\t'):break
  ann=pd.read_csv(f,sep='\t',names=l.rstrip('\n').split('\t'),dtype=str,on_bad_lines='skip',low_memory=False)
 mapping=dict(zip(ann.ID,ann['Gene symbol']))
 meta=collections.defaultdict(list)
 vals=[]; ids=[]
 with gzip.open('data/raw/'+g+'.gz','rt') as f:
  for l in f:
   if l.startswith('!Sample_') and any(l.startswith('!Sample_'+x) for x in ['title','characteristics','geo_accession']):
    a=next(csv.reader([l],delimiter='\t'));meta[a[0]].append(a[1:])
   if l.startswith('!series_matrix_table_begin'):break
  header=next(csv.reader([next(f)],delimiter='\t'))[1:]
  for l in f:
   if l.startswith('!'):break
   key,_,rest=l.partition('\t'); key=key.strip('"')
   if mapping.get(key) in genes:
    vals.append(np.fromstring(rest.replace('\t',' '),sep=' '));ids.append((key,mapping[key]))
 x=pd.DataFrame(vals,index=pd.MultiIndex.from_tuples(ids,names=['probe','gene']),columns=header)
 print(g,'probes',x.groupby(level='gene').size().to_dict(),'range',float(x.min().min()),float(x.max().max()))
 return meta,x
m,x=read('GSE33000','GPL4372')
ch=m['!Sample_characteristics_ch2']
d=pd.DataFrame({'age':[float(re.search(r'\d+',s).group()) for s in ch[1]],'sex':[s.split(': ')[-1] for s in ch[2]],'status':[s.split(': ')[-1] for s in ch[3]]},index=x.columns)
print('status',d.status.value_counts().to_dict())
# median across probes, expressed on supplied scale
v=x.groupby(level='gene').median().T
d=d.join(v)
d['group']=d.status.map({"Alzheimer's disease":'AD',"Huntington's disease":'HD','non-demented':'control'})
d['neuronal']=d[['SNAP25','SYT1','SYP','TUBB3']].apply(lambda s:(s-s.mean())/s.std()).mean(axis=1)
d.to_csv('analysis/tables/33000_samples.csv')
rows=[]
for gene in genes:
 if gene not in d.columns: continue
 for adj in [False,True] if gene=='MAPT' else [False]:
  formula=gene+' ~ C(group, Treatment(reference="control")) + age + C(sex)'+(' + neuronal' if adj else '')
  fit=smf.ols(formula,d).fit(cov_type='HC3')
  for term in fit.params.index:
   if 'T.AD' in term or 'T.HD' in term:
    ci=fit.conf_int().loc[term]
    rows.append([gene,adj,'AD' if 'T.AD' in term else 'HD',fit.params[term],*ci,fit.pvalues[term],int(fit.nobs)])
r=pd.DataFrame(rows,columns=['gene','neuron_adjusted','contrast','beta','lo','hi','p','n'])
r['q']=multipletests(r.p,method='fdr_bh')[1];r.to_csv('analysis/tables/33000_results.csv',index=False)
print(r.round(4).to_string(index=False))
m,x=read('GSE48350','GPL570')
ch=m['!Sample_characteristics_ch1']
stage=[next((s.split(': ')[-1] for s in col if s.startswith('braak stage:')),None) for col in zip(*ch)]
region=[next(s.split(': ')[-1] for s in col if s.startswith('brain region:')) for col in zip(*ch)]
age=[float(next(s.split(': ')[-1] for s in col if s.startswith('age (yrs):'))) for col in zip(*ch)]
sex=[next(s.split(': ')[-1] for s in col if s.startswith('gender:')) for col in zip(*ch)]
donor=[(re.search(r'indiv(\d+)',s).group(0) if re.search(r'indiv(\d+)',s) else re.search(r'AD_\d+$',s).group(0)) for s in m['!Sample_title'][0]]
d=pd.DataFrame({'stage':pd.Series(stage).map({'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6}).values,'region':region,'age':age,'sex':sex,'donor':donor},index=x.columns)
d=d.join(np.log2(x.clip(lower=0.01)).groupby(level='gene').median().T)
d['neuronal']=d[['SNAP25','SYT1','SYP','TUBB3']].apply(lambda s:(s-s.mean())/s.std()).mean(axis=1)
print('stage counts',d.stage.value_counts().sort_index().to_dict())
d=d.dropna(subset=['stage']);print('stage donors',len(d),d.donor.nunique(),d.region.value_counts().to_dict())
rows=[]
for gene in genes:
 if gene not in d.columns: continue
 for adj in [False,True] if gene=='MAPT' else [False]:
  fit=smf.ols(gene+' ~ stage + age + C(sex) + C(region)'+(' + neuronal' if adj else ''),d).fit(cov_type='cluster',cov_kwds={'groups':d.donor})
  ci=fit.conf_int().loc['stage'];rows.append([gene,adj,fit.params['stage'],*ci,fit.pvalues['stage']])
r=pd.DataFrame(rows,columns=['gene','neuron_adjusted','beta','lo','hi','p']);r['q']=multipletests(r.p,method='fdr_bh')[1]
r.to_csv('analysis/tables/48350_stage.csv',index=False);d.to_csv('analysis/tables/48350_stage_samples.csv')
print(r.round(4).to_string(index=False))
