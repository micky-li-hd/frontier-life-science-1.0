from Bio import SeqIO
from difflib import SequenceMatcher
from pathlib import Path
r=Path('/app/data/raw')
def seq(a):return str(SeqIO.read(r/(a+'.fa'),'fasta').seq)
refs={n:seq(a) for n,a in [('BCR','NM_004327.4'),('ABL1','NM_005157.6')]}
for a in ['PZ808302.1','PZ808301.1','EU394718.1','S72478.1','EF158045.1']:
 s=seq(a); print(a,len(s))
 for n,ref in refs.items():
  b=SequenceMatcher(None,s,ref,autojunk=False).get_matching_blocks()
  print(n,[(v.a,v.b,v.size) for v in b if v.size>=20])
