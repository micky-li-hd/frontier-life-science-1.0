import gzip,csv,collections, numpy as np,pandas as pd,statsmodels.api as sm
from scipy import stats
def read(f):
 meta=collections.defaultdict(list); rows={}; table=False
 with gzip.open(f,'rt') as h:
  for l in h:
   v=next(csv.reader([l],delimiter='\t'))
   if l.startswith('!series_matrix_table_begin'):table=True;continue
   if l.startswith('!series_matrix_table_end'):break
   if not table and v:meta[v[0]].append(v[1:])
   elif table and v and v[0] in ['A_23_P502464','A_23_P204791','A_24_P934355','A_32_P332320','A_23_P70849','4843_at','4842_at','4846_at']:
    rows[v[0]]=np.array(v[1:],float)
 return meta,rows
def find(m,key,prefix):
 for row in m[key]:
  if row and row[0].startswith(prefix):return [x.split(': ',1)[-1] for x in row]
 raise Exception(prefix)
for study in ['GSE63142','GSE67472']:
 m,rows=read('analysis/'+study+'.full.gz')
 print('\n',study,'probes',list(rows))
 if study=='GSE63142':
  group=find(m,'!Sample_characteristics_ch1','individual:')
  print(collections.Counter(group))
  contrasts=[('not severe asthmatic','control'),('severe asthmatic','control'),('severe asthmatic','not severe asthmatic')]
 else:
  group=find(m,'!Sample_characteristics_ch1','disease state:')
  print(collections.Counter(group))
  th=find(m,'!Sample_characteristics_ch1','th2 group:')
  group=[('asthma '+t if g=='asthma' else g) for g,t in zip(group,th)]
  contrasts=[('asthma high','healthy'),('asthma low','healthy'),('asthma high','asthma low'),('asthma','healthy')]
 for a,b in contrasts:
  g=np.array(group)
  if a=='asthma':g=np.array(['asthma' if x.startswith('asthma') else x for x in g])
  mask=(g==a)|(g==b); z=(g[mask]==a).astype(float)
  for probe,y in rows.items():
   x=y[g==a];w=y[g==b]
   if min(len(x),len(w))<2:continue
   t=stats.ttest_ind(x,w,equal_var=False)
   se=np.sqrt(x.var(ddof=1)/len(x)+w.var(ddof=1)/len(w))
   df=(se**4)/( (x.var(ddof=1)/len(x))**2/(len(x)-1)+(w.var(ddof=1)/len(w))**2/(len(w)-1))
   ci=stats.t.ppf(.975,df)*se
   d=x.mean()-w.mean()
   print(a,'vs',b,probe,'n',len(x),len(w),'means',round(x.mean(),3),round(w.mean(),3),'delta',round(d,3),'CI',np.round([d-ci,d+ci],3),'p',round(t.pvalue,5))
   if study=='GSE67472' and probe=='4843_at':
    age=np.array(find(m,'!Sample_characteristics_ch1','age:'),float)
    sex=np.array(find(m,'!Sample_characteristics_ch1','gender:'))=='female'
    X=sm.add_constant(np.column_stack([z,age[mask],sex[mask]]))
    fit=sm.OLS(y[mask],X).fit(cov_type='HC3')
    print('age sex adjusted HC3',round(fit.params[1],3),np.round(fit.conf_int()[1],3),round(fit.pvalues[1],5))
