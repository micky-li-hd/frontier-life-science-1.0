import pandas as pd,numpy as np,os
from scipy.stats import mannwhitneyu
x=pd.read_csv('/app/analysis/tables/geo.csv')
a=x[x.series=='GSE29370']
groups={'primary MPM':a[a.source.str.contains('malignant.*primary',case=False)],'reactive mesothelial':a[a.source.str.contains('reactive',case=False)],'transformed normal':a[a.source.str.contains('transformant',case=False)],'MPM established lines':a[a.source.str.contains('malignant',case=False)&~a.source.str.contains('primary',case=False)]}
for k,z in groups.items():print('29370',k,len(z),'BUB1 median',z['209642_at'].median())
u=groups['primary MPM']['209642_at'];v=groups['reactive mesothelial']['209642_at']
print('29370 primary minus reactive median',u.median()-v.median(),'MW exact',mannwhitneyu(u,v,method='exact').pvalue)
b=x[x.series=='GSE12345'];u=b[b.title.str.contains('meso ',case=False)]['209642_at'];v=b[b.title.str.contains('ctrl ',case=False)]['209642_at']
print('12345 tissue n',len(u),len(v),'medians',u.median(),v.median(),'MW exact',mannwhitneyu(u,v,method='exact').pvalue)
if os.path.exists('/app/analysis/tables/geo21750.csv'):
 c=pd.read_csv('/app/analysis/tables/geo21750.csv')
 print(c[['title','source','209642_at']].to_string(index=False))
