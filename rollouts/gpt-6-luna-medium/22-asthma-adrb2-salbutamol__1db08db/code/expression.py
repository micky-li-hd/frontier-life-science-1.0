import pandas as pd,numpy as np,zlib,gzip,csv,io,itertools
from scipy.stats import mannwhitneyu
genes=['ADRB2','ADRB1','ADRB3','ACTA2','MYH11','CHRM3','GNAS','CREB1','PDE4D']
b=zlib.decompressobj(31).decompress(open('data/raw/disease1.gz','rb').read()).decode()
lines=b.splitlines(keepends=True)
rows=[l.rstrip('\n').split('\t') for l in lines[1:] if l.endswith('\n')]
d=pd.DataFrame(rows,columns=lines[0].strip().split('\t'))
d=d[d.Chr.str.fullmatch(r'chr(?:[0-9]+|X|Y|M)')]
meta=gzip.open('data/raw/GSE119578.gz','rt').read().splitlines()
def vals(prefix):
 return next(next(csv.reader([l],delimiter='\t'))[1:] for l in meta if l.startswith(prefix))
titles=vals('!Sample_title')
dis=next(next(csv.reader([l],delimiter='\t'))[1:] for l in meta if l.startswith('!Sample_characteristics_ch1') and '"disease:' in l)
cols=list(d.columns[6:])
norm=lambda s:s.lower().replace('-','').replace('_','').replace(' ','').replace('rpkm','')
idx=[next(i for i,t in enumerate(titles) if norm(t)==norm(c)) for c in cols]
asth=np.array([dis[i]=='disease: Asthmatic' for i in idx])
print('disease column labels',list(zip(cols,[dis[i] for i in idx])))
for g in genes:
 rr=d[d.GeneName==g]
 if len(rr)!=1: print(g,'rows',len(rr));continue
 x=rr.iloc[0,6:].astype(float).to_numpy()
 a=np.log2(x+0.1)
 obs=a[asth].mean()-a[~asth].mean()
 diffs=[]
 for ix in itertools.combinations(range(len(a)),sum(asth)):
  mask=np.zeros(len(a),bool);mask[list(ix)]=True
  diffs.append(a[mask].mean()-a[~mask].mean())
 p=np.mean(np.abs(diffs)>=abs(obs)-1e-10)
 print(g,'RPKM asthma/control median',round(np.median(x[asth]),4),round(np.median(x[~asth]),4),'log2(+0.1) difference',round(obs,4),'exact permutation p',round(p,4))
f=pd.read_csv('data/raw/GSE52778_All_Sample_FPKM_Matrix.txt.gz',sep=r'\s+')
ac=[c for c in f if c.startswith('Alb_LL')]
uc=[c for c in f if c.startswith('Untreated_LL')]
print('FPKM columns',ac,uc)
for g in genes+['NR4A1','NR4A2','RGS2','IL6','FOS','JUN']:
 r=f[f.gene_short_name==g]
 if len(r)!=1:print(g,'rows',len(r));continue
 a=r[ac].iloc[0].astype(float).to_numpy()
 u=r[uc].iloc[0].astype(float).to_numpy()
 print(g,'Alb',np.round(a,3),'untreated',np.round(u,3),'mean log2(+0.1) difference',round(np.log2(a+.1).mean()-np.log2(u+.1).mean(),4))
