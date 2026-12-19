import json,csv,collections,re
j=json.load(open('data/raw/clinvar/HAE_esummary_all.json'))
rows=[]
for uid,r in j.items():
 gc=r.get('germline_classification') or {}
 traits='; '.join(t.get('trait_name','') for t in gc.get('trait_set',[]))
 genes=';'.join(g.get('symbol','') for g in r.get('genes',[]))
 rows.append(dict(uid=uid,accession=r.get('accession_version'),title=r.get('title'),genes=genes,
  classification=gc.get('description'),review_status=gc.get('review_status'),traits=traits,
  molecular_consequence=';'.join(r.get('molecular_consequence_list',[])),protein_change=r.get('protein_change')))
with open('analysis/tables/hae_trait_clinvar_parsed.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n'); w.writeheader(); w.writerows(rows)
print('N',len(rows))
print('\nGene counts all / P-LP / expert-reviewed P-LP / any KLKB1')
allc=collections.Counter(); pc=collections.Counter(); expert=collections.Counter()
for x in rows:
 for g in set(x['genes'].split(';')):
  allc[g]+=1
  if x['classification'] in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'):
   pc[g]+=1
   if 'expert panel' in x['review_status'] or 'practice guideline' in x['review_status']:
    expert[g]+=1
for g,n in allc.most_common():
 print(g,n,'P/LP',pc[g],'expert P/LP',expert[g])
print('\nP/LP unique variant titles per gene')
for g in pc:
 print('\n',g)
 seen=set()
 for x in rows:
  if g in x['genes'].split(';') and x['classification'] in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'):
   t=re.sub(r'^.*?\(([^)]*)\):','',x['title'])
   if x['title'] not in seen:
    print(x['accession'],x['classification'],x['review_status'],x['title'],'|',x['traits'])
    seen.add(x['title'])
