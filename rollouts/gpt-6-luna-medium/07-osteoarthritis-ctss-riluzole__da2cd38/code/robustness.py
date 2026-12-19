import pandas as pd,numpy as np
from scipy import stats
a=pd.read_csv('oa.gz',sep='\t',index_col=0);b=pd.read_csv('normal.gz',sep='\t',index_col=0)
x=a.loc['CTSS'].drop(['Average OA','Max']).to_numpy();y=b.loc['CTSS'].drop(['Average Normal','Max']).to_numpy()
rng=np.random.default_rng(19)
boot=np.mean(rng.choice(x,(20000,len(x))),axis=1)-np.mean(rng.choice(y,(20000,len(y))),axis=1)
print('bulk difference CI bootstrap',np.quantile(boot,[.025,.975]))
for name,xx,yy in [('cart labels',x[:10],y[:8]),('other labels',x[10:],y[8:])]:
 print(name,'diff',xx.mean()-yy.mean(),'MW',stats.mannwhitneyu(xx,yy).pvalue)
p=pd.read_csv('pseudobulk_cpm.csv',index_col=[0,1]);print('cluster median CPM',p.groupby(level=1)[['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN']].median().round(2).to_string())
q=np.log1p(p.drop(columns='total'))
for g in ['MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN']:
 def resid(v):return v-v.groupby(level=0).transform('mean')
 r=stats.pearsonr(resid(q.CTSS),resid(q[g])).statistic
 leave=[]
 for donor in q.index.get_level_values(0).unique():
  sub=q.loc[q.index.get_level_values(0)!=donor]
  leave.append(stats.pearsonr(resid(sub.CTSS),resid(sub[g])).statistic)
 print('within donor logCPM Pearson',g,round(r,3),'leave-one range',np.round([min(leave),max(leave)],3))
