import json, math
from pathlib import Path
from scipy.stats import norm
def load(n): return json.loads(Path('/app/analysis/'+n+'.json').read_text())
def extract(n,term):
 j=load(n)
 return next(o for o in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'] if term in o['title'])
def vals(o,idx=0):
 return [float(x['value']) for x in o['classes'][idx]['categories'][0]['measurements']]
def den(o): return [int(x['value']) for x in o['denoms'][0]['counts']]
def possible(p,n):
 return [k for k in range(n+1) if p-0.5<=100*k/n<p+0.5]
def wilson(k,n):
 z=norm.ppf(.975); p=k/n; d=1+z*z/n
 c=(p+z*z/(2*n))/d
 h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
 return c-h,c+h
def diff(k,n,l,m):
 p,q=k/n,l/m; a,b=wilson(k,n);c,d=wilson(l,m)
 return p-q,p-q-math.hypot(p-a,d-q),p-q+math.hypot(b-p,q-c)
for n,term,i,j in [('NCT00174915','Last Three Serum',3,4),('NCT00325195','Plasma Uric Acid (PUA) Responder',0,2),('NCT00325195','Reduction in Tophus Burden',0,2)]:
 o=extract(n,term); v=vals(o); ns=den(o)
 print(n,term,'percent',v,'n',ns)
 ks=possible(v[i],ns[i]); ls=possible(v[j],ns[j])
 print('compatible counts',ks,ls,'difference and 95% Newcombe interval range',[(round(min(x[t] for x in [diff(k,ns[i],l,ns[j]) for k in ks for l in ls]),4),round(max(x[t] for x in [diff(k,ns[i],l,ns[j]) for k in ks for l in ls]),4)) for t in range(3)])
o=extract('NCT00174915','Percent Change From Baseline in Serum Urate Levels at Week 28')
print('week28 urate percent change',vals(o))
o=extract('NCT00174915','Requiring Treatment for a Gout Flare')
print('weeks8-28 flare percentages',vals(o),'n',den(o))
o=extract('NCT00325195','Gout Flare Per')
print('months1-3,4-6 flare percentages',vals(o,0),vals(o,1))
o=extract('NCT00829829','Number of Gout Flares Per Participant')
print('16 week flares per participant',vals(o),'n',den(o))
o=extract('NCT02956278','Percent Change Uric Acid')
print('single dose maximum percent change as recorded',vals(o),'n',den(o))
