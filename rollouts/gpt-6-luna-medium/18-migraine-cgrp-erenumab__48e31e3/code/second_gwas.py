import gzip,csv
genes={'CALCA':(11,14966622,14972357),'CALCRL':(2,187341946,187448506),'RAMP1':(2,237858893,237923438)}
out={g:[] for g in genes}; n=0; sig=0
with gzip.open('/app/data/raw/GCST90077745.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  try:
   ch=int(r['chromosome']); pos=int(r['base_pair_location']); p=float(r['p_value'])
  except (ValueError,TypeError): continue
  n+=1;sig+=p<5e-8
  for g,(c,a,b) in genes.items():
   if ch==c and a-100000<=pos<=b+100000: out[g].append(r)
print('genome rows',n,'significant',sig)
for g,rr in out.items():
 c,a,b=genes[g]
 with open('/app/analysis/UKB_'+g+'.tsv','w') as f:
  w=csv.DictWriter(f,fieldnames=rr[0].keys(),delimiter='\t');w.writeheader();w.writerows(rr)
 for label,sub in [('gene',[r for r in rr if a<=int(r['base_pair_location'])<=b]),('flanks',[r for r in rr if not a<=int(r['base_pair_location'])<=b])]:
  sub.sort(key=lambda r:float(r['p_value']))
  print(g,label,len(sub),'sig',sum(float(r['p_value'])<5e-8 for r in sub),'top',[(r['Name'],r['p_value'],r['odds_ratio'],r['standard_error']) for r in sub[:3]])
