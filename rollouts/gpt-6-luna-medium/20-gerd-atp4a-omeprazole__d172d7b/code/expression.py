import gzip,glob,os,numpy as np,csv
genes=['ATP4A','ATP4B','ATP1A1','ATP1B1','KCNQ1','KCNE2','HRH2','CHRM3','CCKBR','GAST','HDC','PGA3','PGC','MUC5AC','MUC6','EPCAM','PTPRC','COL1A1']
out=[]
for f in sorted(glob.glob('/app/data/raw/*processed*.gz')):
 try:
  if 'GSM3954954' in f: continue
  with gzip.open(f,'rt') as h:
   head=h.readline().rstrip('\n').split('\t'); n=len(head)
   data={}
   for l in h:
    a=l.rstrip('\n').split('\t')
    if a[0] in genes:
     assert len(a)==n+1,(a[0],len(a),n)
     data[a[0]]=np.array(a[1:],dtype=int)
  if not data: continue
  print(os.path.basename(f),n,'genes',len(data))
  for g in genes:
   if g not in data: continue
   v=data[g]; out.append([os.path.basename(f),g,n,int(v.sum()),int((v>0).sum()),float((v>0).mean())])
  if 'ATP4A' in data and 'ATP4B' in data:
   a=data['ATP4A']>0;b=data['ATP4B']>0
   print(' ATP4A+,B+,both,expected',a.sum(),b.sum(),(a&b).sum(),round(a.mean()*b.mean()*n,1))
 except (EOFError,OSError) as e: print('skip incomplete',f)
with open('/app/analysis/tables/expression.csv','w') as h:
 w=csv.writer(h);w.writerow(['sample','gene','cells','counts','detected','fraction']);w.writerows(out)
