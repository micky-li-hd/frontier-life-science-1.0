import csv
genes={'CALCA':('11',14966622,14972357),'CALCRL':('2',187341946,187448506),'RAMP1':('2',237858893,237923438)}
for g,(_,a,b) in genes.items():
 rows=list(csv.reader(open('/app/analysis/'+g+'.tsv'),delimiter='\t'))
 def stats(rr):
  rr=sorted(rr,key=lambda r:float(r[6]))
  print(' n',len(rr),'P<5e-8',sum(float(r[6])<5e-8 for r in rr),'top',[(r[1],r[4],r[5],float(r[6]),float(r[8]),float(r[9])) for r in rr[:5]])
 print(g,'gene'); stats([r for r in rows if a<=int(r[1])<=b])
 print(g,'flanks'); stats([r for r in rows if not a<=int(r[1])<=b])
