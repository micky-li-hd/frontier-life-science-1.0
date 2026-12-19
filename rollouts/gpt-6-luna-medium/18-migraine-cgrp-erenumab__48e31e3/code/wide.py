exec(open('/app/analysis/genetics.py').read().split("for gene,ch,a,b in")[0])
for gene,ch,a,b in [('CALCA','11',14966622,14972357),('CALCRL','2',187341946,187448506)]:
 rr=fetch(ch,a-1000000,b+1000000)
 open('/app/analysis/'+gene+'_wide.tsv','w').write('\n'.join(rr)+'\n')
 rr.sort(key=lambda x:float(x.split('\t')[6]))
 print(gene,len(rr),'significant',sum(float(x.split('\t')[6])<5e-8 for x in rr),flush=True)
 for x in rr[:8]:
  v=x.split('\t');print(v[:10],flush=True)
