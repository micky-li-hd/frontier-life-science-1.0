import pandas as pd,numpy as np
from scipy.stats import norm
d=pd.read_csv('/app/analysis/tables/finngen_tyk2.tsv',sep='\t').set_index('rsids')
g=pd.read_csv('/app/analysis/tables/eur_dosage.tsv',sep='\t')
rs=['rs34536443','rs35251378','rs11085727','rs2304256','rs12720356']
print('dosage means',g[rs].mean().round(4).to_dict())
print('signed LD\n',g[rs].corr().round(3))
for v in rs:
 row=d.loc[v];b=row.beta;s=row.sebeta
 print(v,'beta',b,'SE',s,'OR',np.exp(b).round(3),'CI',np.exp([b-1.96*s,b+1.96*s]).round(3),'p',row.pval)
for x,y in [('rs34536443','rs2304256'),('rs2304256','rs34536443'),('rs12720356','rs34536443')]:
 r=g[x].corr(g[y]);zx=d.loc[x].beta/d.loc[x].sebeta;zy=d.loc[y].beta/d.loc[y].sebeta
 z=(zx-r*zy)/np.sqrt(1-r*r)
 print(x,'conditioned on',y,'r',round(r,3),'approx z',round(z,3),'p',2*norm.sf(abs(z)))
