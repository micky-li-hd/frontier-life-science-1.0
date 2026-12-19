import gzip,glob,numpy as np,os,csv
rng=np.random.default_rng(17)
targets=['ATP4A','ATP4B','ATP1A1','ATP1B1','KCNQ1','KCNE2','PGC','MUC5AC','EPCAM','PTPRC']
rows=[]
for f in sorted(glob.glob('/app/data/raw/*processed*.gz')):
 if 'GSM3954954' in f: continue
 with gzip.open(f,'rt') as h:
  n=len(h.readline().rstrip('\n').split('\t')); total=np.zeros(n,dtype=np.int64); d={}
  for line in h:
   gene,vals=line.rstrip('\n').split('\t',1)
   v=np.fromstring(vals,sep='\t',dtype=np.int64)
   if len(v)!=n: raise ValueError((gene,len(v),n))
   total+=v
   if gene in targets: d[gene]=v>0
 bins=np.searchsorted(np.unique(np.quantile(total,np.arange(1,10)/10)),total,side='right')
 a=d['ATP4A']
 for g in targets[1:]:
  b=d[g]; obs=int((a&b).sum()); expected=0.; null=np.zeros(500,dtype=int)
  for k in np.unique(bins):
   idx=np.flatnonzero(bins==k); aa=a[idx];bb=b[idx]; expected+=aa.sum()*bb.mean()
   for j in range(500): null[j]+=(aa & rng.permutation(bb)).sum()
  rows.append([os.path.basename(f),g,n,int(a.sum()),int(b.sum()),obs,expected,(1+int((null>=obs).sum()))/501])
  if g in ['ATP4B','ATP1B1']: print(os.path.basename(f),g,'n',n,'A',a.sum(),'B',b.sum(),'both',obs,'depth expected',round(expected,2),'perm p',round(rows[-1][-1],4))
with open('/app/analysis/tables/strata.csv','w') as h:
 w=csv.writer(h);w.writerow(['sample','partner','cells','A_detected','partner_detected','both','depth_expected','permutation_p']);w.writerows(rows)
