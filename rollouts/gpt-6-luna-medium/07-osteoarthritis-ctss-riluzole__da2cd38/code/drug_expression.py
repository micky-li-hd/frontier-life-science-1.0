import pandas as pd,numpy as np,itertools
from scipy import stats
def table(f,start,end):
 lines=open(f,encoding='utf8',errors='replace').read().splitlines()
 a=lines.index(start)+1;b=lines.index(end)
 import io
 return pd.read_csv(io.StringIO('\n'.join(lines[a:b])),sep='\t',dtype=str,low_memory=False)
p=table('GPL10558.soft','!platform_table_begin','!platform_table_end')
probes=p.loc[p.Symbol.eq('CTSS'),'ID'].tolist()
print('CTSS probes',probes)
data={}
for i in range(2537237,2537243):
 t=table(f'GSM{i}.soft','!sample_table_begin','!sample_table_end').set_index('ID_REF')
 data[str(i)]=pd.to_numeric(t.loc[probes,'VALUE'])
d=pd.DataFrame(data);print(d.to_string())
for probe,row in d.iterrows():
 x=row.to_numpy(dtype=float);a=x[:3];b=x[3:]
 obs=b.mean()-a.mean()
 diffs=[]
 for inds in itertools.combinations(range(6),3):
  mask=np.zeros(6,dtype=bool);mask[list(inds)]=True
  diffs.append(x[mask].mean()-x[~mask].mean())
 print(probe,'vehicle mean',round(a.mean(),3),'riluzole mean',round(b.mean(),3),'difference',round(obs,3),'exact unpaired permutation p',np.mean(np.abs(diffs)>=abs(obs)-1e-9))
