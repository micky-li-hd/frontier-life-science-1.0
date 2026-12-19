import sys,requests
sys.path.insert(0,'/app/analysis/lib')
import pysam
base='https://storage.googleapis.com/finngen-public-data-r11/summary_stats/'
name='finngen_R11_I9_CORATHER.gz'
idx='/app/data/raw/'+name+'.tbi'
r=requests.get(base+name+'.tbi',timeout=60);print('index',r.status_code,len(r.content),flush=True);open(idx,'wb').write(r.content)
f=pysam.TabixFile(base+name,index=idx)
print('contigs',f.contigs[:8], 'header',list(f.header)[:4],flush=True)
for c in ['17','chr17']:
 if c in f.contigs:
  rows=list(f.fetch(c,41866915,41930551)); print('rows',len(rows),flush=True)
  open('/app/analysis/cad.tsv','w').write('\n'.join(rows)+'\n')
  print('first',rows[:2])
