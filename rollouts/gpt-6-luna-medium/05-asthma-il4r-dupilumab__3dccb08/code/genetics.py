import pandas as pd,numpy as np
d=pd.read_csv('/app/analysis/tables/asthma_region.tsv',sep='\t',header=None)
g=d[d[1].between(27324989,27376099)]
print('region rows',len(d),'gene rows',len(g))
print('gene top by meta -log10p')
print(g.nlargest(8,8)[[1,2,3,6,7,8]].to_string(index=False,header=['pos','ref','alt','beta','se','neglog10p']))
print('gene p<5e-8',int((g[8]>-np.log10(5e-8)).sum()))
