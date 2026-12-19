import json,collections
from scipy.stats import fisher_exact
r=json.load(open('proof/raw/clinvar.json'))
groups={'frameshift variant','nonsense','splice donor variant','splice acceptor variant'}
rows=[]
for k,v in r.items():
 g=v.get('germline_classification') or {}
 trait=any(t.get('trait_name')=='Deficiency of pyruvate kinase' for t in g.get('trait_set',[]))
 cs=set(v.get('molecular_consequence_list') or [])
 typ='disruptive' if cs & groups else 'synonymous' if 'synonymous variant' in cs else 'other'
 rows.append((typ,trait,g.get('description'),k,v['title']))
for typ in ['disruptive','synonymous','other']:
 subset=[x for x in rows if x[0]==typ]
 print(typ,'total',len(subset),'deficiency labeled',sum(x[1] for x in subset),'classifications',dict(collections.Counter(x[2] for x in subset if x[1])))
a=sum(x[0]=='disruptive' and x[1] for x in rows)
b=sum(x[0]=='disruptive' and not x[1] for x in rows)
c=sum(x[0]=='synonymous' and x[1] for x in rows)
d=sum(x[0]=='synonymous' and not x[1] for x in rows)
print('table',[[a,b],[c,d]],'Fisher OR,p',fisher_exact([[a,b],[c,d]]))
print('Deficiency-labeled records by consequence and classification')
for typ in ['disruptive','synonymous','other']:
 subset=[x for x in rows if x[0]==typ and x[1]]
 pathogenic=sum(x[2] in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'] for x in subset)
 print(typ,'pathogenic/likely',pathogenic,'of',len(subset))
for k,v in r.items():
 if k in ['5007857','5007847','3775965']:
  for item in v.get('variation_set') or []:
   sp=item.get('canonical_spdi','').split(':')
   if len(sp)==4: print(k,'genomic allele length change',len(sp[3])-len(sp[2]),'modulo 3',(len(sp[3])-len(sp[2]))%3)
