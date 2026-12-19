import pandas as pd,numpy as np
from scipy import stats
d=pd.read_csv('paired_controls.csv')
d[['donor','state']]=d.title.str.extract(r'RAAK_(\d+)_(\w+)')
def delta(g):
 p=d.pivot(index='donor',columns='state',values=g).dropna(subset=['OA','Preserved'])
 return p.OA-p.Preserved
x=delta('CTSS')
for g in ['MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1a','COL2A1b','ACAN']:
 y=delta(g).reindex(x.index)
 print(g,'paired delta Spearman',round(stats.spearmanr(x,y).statistic,3),'p',round(stats.spearmanr(x,y).pvalue,4))
