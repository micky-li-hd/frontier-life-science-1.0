exec(open('/app/analysis/genetics.py').read().split("for gene,ch,a,b in")[0])
for g,ch,a,b in [('TRPM8','2',233917373,234019522),('PHACTR1','6',12716312,13290446)]:
 rr=fetch(ch,a,b);open('/app/analysis/'+g+'_control.tsv','w').write('\n'.join(rr)+'\n')
 rr.sort(key=lambda x:float(x.split('\t')[6]))
 print(g,len(rr),'significant',sum(float(x.split('\t')[6])<5e-8 for x in rr),'top',rr[:2])
