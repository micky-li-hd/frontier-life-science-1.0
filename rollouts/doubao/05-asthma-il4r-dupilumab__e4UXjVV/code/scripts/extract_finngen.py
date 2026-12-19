import pysam,time,csv,json
from pathlib import Path
url='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_J10_ASTHMA_EXMORE.gz'
out=Path('/app/analysis/data/finngen_J10_ASTHMA_EXMORE_16_27.1_27.6.tsv')
f=pysam.TabixFile(url)
print('header:',f.header[0])
t=time.time(); n=0
with out.open('w') as h:
 h.write(f.header[0]+'\n')
 for row in f.fetch('16',27100000,27600000):
  h.write(row+'\n'); n+=1
print('rows',n,'seconds',round(time.time()-t,2),'output',out,'bytes',out.stat().st_size)
