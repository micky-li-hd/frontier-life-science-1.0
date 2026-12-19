import json,glob,re,collections,csv,os
files=sorted(glob.glob('analysis/data/clinvar_summaries/*.json'))
records={}
for f in files:
 x=json.load(open(f)); res=x.get('result',{})
 for uid in res.get('uids',[]):
  r=res[uid]
  if any(g.get('symbol')=='GLA' for g in r.get('genes',[])):
   records[r['accession']]=r
print('files',len(files),'GLA-containing VCV records',len(records))
print('top keys',sorted(next(iter(records.values())).keys()))
classes=collections.Counter(r.get('germline_classification',{}).get('description','') for r in records.values())
print('\nALL CLASSIFICATIONS')
for k,v in classes.most_common(): print(v,repr(k))
fabry=[]; nonfabry=[]
for r in records.values():
 traits=[t.get('trait_name','') for t in r.get('germline_classification',{}).get('trait_set',[])]
 (fabry if any('fabry' in t.lower() for t in traits) else nonfabry).append(r)
print('\nFabry-trait records',len(fabry),'other/no Fabry',len(nonfabry))
print('Fabry classes')
for k,v in collections.Counter(r.get('germline_classification',{}).get('description','') for r in fabry).most_common(): print(v,k)
print('Fabry trait names')
for k,v in collections.Counter(t.get('trait_name','') for r in fabry for t in r.get('germline_classification',{}).get('trait_set',[])).most_common(20): print(v,k)
print('molecular consequences')
for k,v in collections.Counter(c for r in records.values() for c in r.get('molecular_consequence_list',[])).most_common(): print(v,k)
print('variant types')
for k,v in collections.Counter(vs.get('variant_type','') for r in records.values() for vs in r.get('variation_set',[])).most_common(): print(v,k)
print('\nfirst 10 P/LP Fabry with protein_change')
n=0
for r in fabry:
 cl=r.get('germline_classification',{}).get('description','')
 if cl in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'):
  print(r['accession'],r.get('title'),'protein_change=',repr(r.get('protein_change')),'mol=',r.get('molecular_consequence_list'),'review=',r.get('germline_classification',{}).get('review_status'))
  n+=1
  if n>=10: break
# write flattened CSV
rows=[]
for acc,r in sorted(records.items()):
 gc=r.get('germline_classification',{}); traits=[t.get('trait_name','') for t in gc.get('trait_set',[])]
 vs=r.get('variation_set',[{}])[0]
 locs=[l for l in vs.get('variation_loc',[]) if l.get('assembly_name')=='GRCh38' and l.get('status')=='current'] or [l for l in vs.get('variation_loc',[]) if l.get('assembly_name')=='GRCh38']
 loc=locs[0] if locs else {}
 rows.append(dict(accession=acc,title=r.get('title',''),classification=gc.get('description',''),review_status=gc.get('review_status',''),date_last_evaluated=gc.get('last_evaluated',''),traits='|'.join(traits),fabry=any('fabry' in t.lower() for t in traits),protein_change=r.get('protein_change',''),molecular_consequence='|'.join(r.get('molecular_consequence_list',[])),variant_type=vs.get('variant_type',''),chr=loc.get('chr',''),start=loc.get('start',''),stop=loc.get('stop',''),ref=loc.get('ref',''),alt=loc.get('alt',''),canonical_spdi=vs.get('canonical_spdi',''),allele_freq=json.dumps(vs.get('allele_freq_set',[])),scv='|'.join(r.get('supporting_submissions',{}).get('scv',[])),rcv='|'.join(r.get('supporting_submissions',{}).get('rcv',[]))))
os.makedirs('analysis/out',exist_ok=True)
with open('analysis/out/clinvar_gla_flat.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print('\nwrote analysis/out/clinvar_gla_flat.csv',len(rows))
