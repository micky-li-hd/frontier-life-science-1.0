import csv,math
for g in ['CALCA','CALCRL','RAMP1']:
 fg=list(csv.reader(open('/app/analysis/'+g+'.tsv'),delimiter='\t'))
 uk=list(csv.DictReader(open('/app/analysis/UKB_'+g+'.tsv'),delimiter='\t'))
 lookup={(r[0],int(r[1]),r[2],r[3]):r for r in fg if len(r)>10}
 pairs=[]
 for r in uk:
  c=r['chromosome'];p=int(r['base_pair_location']);o=r['other_allele'];e=r['effect_allele']
  if (c,p,o,e) in lookup: v=lookup[c,p,o,e]; sign=1
  elif (c,p,e,o) in lookup: v=lookup[c,p,e,o]; sign=-1
  else: continue
  try: pairs.append((float(v[6]),float(v[8])*sign,float(r['p_value']),math.log(float(r['odds_ratio'])),r['Name']))
  except (ValueError,ZeroDivisionError): pass
 print(g,'matched',len(pairs),'same direction',sum(x[1]*x[3]>0 for x in pairs))
 print('best FinnGen matched',sorted(pairs)[:2])
