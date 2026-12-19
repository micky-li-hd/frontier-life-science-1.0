import pysam,time
from pathlib import Path
url='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_J10_ASTHMA_EXMORE.gz'
out=Path('/app/analysis/data/finngen_J10_ASTHMA_EXMORE_16_26.8_27.9.tsv')
f=pysam.TabixFile(url); n=0; t=time.time()
with out.open('w') as h:
 h.write(f.header[0]+'\n')
 for row in f.fetch('16',26800000,27900000): h.write(row+'\n'); n+=1
print('rows',n,'seconds',round(time.time()-t,2),'bytes',out.stat().st_size)
