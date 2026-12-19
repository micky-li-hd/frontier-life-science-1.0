import pandas as pd,numpy as np,json,re
from scipy import stats
b=pd.read_csv('analysis/tables/final_breast.csv')
norm=lambda x:re.sub('[^A-Z0-9]','',str(x).upper())
for file,col in [('ccle25_cna','cn25'),('ccle_protein','protein')]:
 d=pd.DataFrame(json.load(open('data/raw/'+file+'.json')))
 d=d[d.sampleId.str.endswith('_BREAST') & (d.entrezGeneId==5925)].copy()
 d['key']=d.sampleId.str.rsplit('_',n=1).str[0].map(norm)
 b=b.merge(d[['key','value']].rename(columns={'value':col}),on='key',how='left',validate='one_to_one')
print('RNA high threshold 3, known seq and RNA',len(b[(b.esr>=3)&b.seq]))
for name,flag,eligible in [
 ('truncating',b.trunc,b.seq & b.esr.notna()),
 ('zero WGS CN',b.cn25==0,b.cn25.notna() & b.esr.notna()),
 ('low RB RNA quartile',b.rbexpr<=b.rbexpr.quantile(.25),b.rbexpr.notna() & b.esr.notna()),
 ('low RB protein quartile',b.protein<=b.protein.quantile(.25),b.protein.notna() & b.esr.notna())]:
 d=b[eligible].copy();d['flag']=flag.loc[d.index]
 print(name,'thresholds RNA/protein',round(b.rbexpr.quantile(.25),3),round(b.protein.quantile(.25),3))
 for high,g in d.groupby(d.esr>=3):
  x=g[g.flag].PRMT5;y=g[~g.flag].PRMT5
  print(' high',high,'n flag/non',len(x),len(y),'means',round(x.mean(),3),round(y.mean(),3))
 print('Spearman RB expression/protein vs PRMT5',stats.spearmanr(d.PRMT5,d.rbexpr if 'RNA' in name else d.protein if 'protein' in name else d.esr))
