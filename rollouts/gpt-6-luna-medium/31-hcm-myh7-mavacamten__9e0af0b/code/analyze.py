import json,re,collections
from scipy.stats import fisher_exact
A=json.load(open('/app/analysis/all.json')); H=json.load(open('/app/analysis/HCM.json')); D=json.load(open('/app/analysis/DCM.json'))
h={x['uid'] for x in H}; d={x['uid'] for x in D}
print('HCM DCM overlap',len(h&d),'H only',len(h-d),'D only',len(d-h))
p={'Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'}
b={'Benign','Likely benign','Benign/Likely benign'}
def cls(x):return x.get('germline_classification',{}).get('description','')
def group(xs):
 c=collections.Counter('P' if cls(x) in p else 'B' if cls(x) in b else 'other' for x in xs)
 return dict(c)
for name,xs in [('HCM',H),('not HCM',[x for x in A if x['uid'] not in h]),('DCM',D)]:
 print(name,group(xs))
def miss(x):
 m=re.search(r'\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)',x.get('title',''))
 return int(m[2]) if m and m[1]!=m[3] and m[3]!='Ter' else None
for name,xs in [('HCM',H),('all',A)]:
 tab=[[0,0],[0,0]]
 for x in xs:
  pos=miss(x)
  if pos and cls(x) in p|b:
   tab[0 if cls(x) in p else 1][0 if pos<=800 else 1]+=1
 print(name,'rows P B cols <=800 >800',tab,'Fisher',fisher_exact(tab))
print('HCM P examples',[(x['title'],cls(x)) for x in H if cls(x) in p and miss(x)][:8])
