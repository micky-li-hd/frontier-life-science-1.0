import json,csv,collections,re
j=json.load(open('data/raw/clinvar/KLKB1_esummary_all.json'))
rows=[]
for uid,r in j.items():
    gc=r.get('germline_classification') or {}
    traits='; '.join(t.get('trait_name','') for t in gc.get('trait_set',[]))
    vs=r.get('variation_set') or []
    locs=[]
    for v in vs:
      for loc in v.get('variation_loc',[]):
       if loc.get('assembly_name')=='GRCh38': locs.append(f"{loc.get('chr')}:{loc.get('start')}-{loc.get('stop')}")
    rows.append(dict(uid=uid,accession=r.get('accession_version'),title=r.get('title'),
      classification=gc.get('description'),review_status=gc.get('review_status'),
      traits=traits,molecular_consequence=';'.join(r.get('molecular_consequence_list',[])),
      protein_change=r.get('protein_change'),location=';'.join(locs),
      scvs=';'.join(r.get('supporting_submissions',{}).get('scv',[]))))
with open('analysis/tables/klkb1_clinvar_parsed.tsv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n'); w.writeheader(); w.writerows(rows)
print('N records',len(rows))
print('\nclassifications:')
for k,v in collections.Counter(x['classification'] for x in rows).most_common(): print(v,k)
print('\ntraits (all):')
for k,v in collections.Counter(x['traits'] for x in rows).most_common(50): print(v,repr(k))
print('\nHAE/angioedema keyword rows:')
for x in rows:
 if re.search(r'angioedema|angio-oedema|HAE|hereditary',x['traits']+' '+x['title'],re.I): print(x)
print('\nPathogenic/likely pathogenic rows:')
for x in rows:
 if x['classification'] in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'):
  print(x['accession'],x['classification'],x['traits'],x['title'],x['review_status'])
