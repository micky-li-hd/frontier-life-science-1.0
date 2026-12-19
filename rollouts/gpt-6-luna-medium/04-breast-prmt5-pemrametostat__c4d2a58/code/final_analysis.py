import json,re,pandas as pd,numpy as np
from scipy import stats
import statsmodels.formula.api as smf
D='data/raw/'
def read(f):return json.load(open(D+f))
norm=lambda x:re.sub('[^A-Z0-9]','',str(x).upper())
genes=['PRMT5 (10419)','PRMT1 (3276)','PRMT3 (10196)','PRMT8 (56341)','PRMT9 (90826)','WDR77 (79084)','MAT2A (4144)','RPL5 (6125)','RB1 (5925)','ESR1 (2099)']
s=pd.read_csv(D+'scores.csv',usecols=['Unnamed: 0']+genes).rename(columns={'Unnamed: 0':'id',**{g:g.split()[0] for g in genes}})
m=pd.read_csv(D+'metadata.csv').rename(columns={'Unnamed: 0':'id'})
a=s.merge(m,on='id',validate='one_to_one')
b=a[a.OncotreeLineage=='Breast'].copy()
b['key']=b.CellLineName.map(norm)
def breastframe(file):
 d=pd.DataFrame(read(file));d=d[d.sampleId.str.endswith('_BREAST')].copy()
 d['key']=d.sampleId.str.rsplit('_',n=1).str[0].map(norm);return d
r=breastframe('ccle25_rna.json').pivot(index='key',columns='entrezGeneId',values='value').rename(columns={2099:'esr',5925:'rbexpr',10419:'prmtexpr'})
b=b.merge(r,left_on='key',right_index=True,how='left',validate='one_to_one')
cn=breastframe('ccle_cna.json'); b=b.merge(cn[['key','value']].rename(columns={'value':'rbcn'}),on='key',how='left',validate='one_to_one')
mut=breastframe('ccle25_mut.json');tr=mut[mut.mutationType.str.contains('Frame_Shift|Nonsense|Splice',case=False,na=False)]
seq={norm(x.rsplit('_',1)[0]) for x in read('ccle_broad_2025_sequenced.json') if x.endswith('_BREAST')}
b['trunc']=b.key.isin(tr.key)
b['seq']=b.key.isin(seq)
b['loss']=np.where(b.rbcn.notna() & b.seq,((b.rbcn==-2)|b.trunc).astype(float),np.nan)
b.to_csv('analysis/tables/final_breast.csv',index=False)
z=b.dropna(subset=['esr','loss']).copy()
print('total breast',len(b),'RNA',b.esr.notna().sum(),'CN',b.rbcn.notna().sum(),'sequenced',b.seq.sum(),'complete',len(z))
print('sorted ESR and loss',z[['CellLineName','ESR1','PRMT5','esr','rbexpr','rbcn','trunc','loss']].sort_values('esr',ascending=False).round(3).to_string(index=False))
def perm(x,y,n=30000):
 x=np.asarray(x);y=np.asarray(y);obs=x.mean()-y.mean();p=np.r_[x,y];rng=np.random.default_rng(42)
 v=np.array([rng.permutation(p) for _ in range(n)])
 dif=v[:,:len(x)].mean(1)-v[:,len(x):].mean(1)
 return round(obs,4),round((1+(np.abs(dif)>=abs(obs)).sum())/(n+1),5)
def boot(x,y):
 rng=np.random.default_rng(42);x=np.asarray(x);y=np.asarray(y)
 d=rng.choice(x,(20000,len(x))).mean(1)-rng.choice(y,(20000,len(y))).mean(1)
 return np.quantile(d,[.025,.975]).round(4)
for threshold in [3,5]:
 z['high']=(z.esr>=threshold).astype(int)
 print('ESR threshold',threshold,'groups',z.groupby(['high','loss']).PRMT5.agg(['count','mean','std']).round(3).to_string())
 for high,g in z.groupby('high'):
  x=g[g.loss==1].PRMT5;y=g[g.loss==0].PRMT5
  if len(x) and len(y):print('loss minus nonloss',high,len(x),len(y),perm(x,y),'bootstrap95',boot(x,y))
print('breast vs other',len(b),len(a)-len(b))
for g in genes:
 k=g.split()[0]
 x=b[k];y=a[a.OncotreeLineage!='Breast'][k]
 print(k,'breast mean',round(x.mean(),3),'other mean',round(y.mean(),3),'difference,p',perm(x,y,2000))
for k in ['esr','rbexpr','rbcn','RB1']:
 print('breast spearman',k,stats.spearmanr(z.PRMT5,z[k]))
z['esr_z']=(z.esr-z.esr.mean())/z.esr.std()
fit=smf.ols('PRMT5 ~ esr_z * loss',z).fit(cov_type='HC3')
print('interaction',pd.DataFrame({'coef':fit.params,'lo':fit.conf_int()[0],'hi':fit.conf_int()[1],'p':fit.pvalues}).round(4).to_string())
