import requests,concurrent.futures,io,pandas as pd
from pathlib import Path
p=Path('/app/analysis/primary');p.mkdir(exist_ok=True)
def fetch(i):
 f=p/(str(i)+'.csv.gz')
 if f.exists():return
 r=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params=dict(acc='GSM'+str(i),targ='self',form='text',view='full'),timeout=90);r.raise_for_status()
 t=r.text.split('!sample_table_begin')[1].split('!sample_table_end')[0].strip()
 d=pd.read_csv(io.StringIO(t),sep='\t');d.to_csv(f,index=False)
 print(i,len(d),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(fetch,range(1174271,1174283)))
