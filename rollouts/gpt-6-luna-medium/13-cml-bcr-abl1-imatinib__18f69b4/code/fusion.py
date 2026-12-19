from Bio import SeqIO
from difflib import SequenceMatcher
from pathlib import Path
root=Path('/app/data/raw')
def seq(a):return str(SeqIO.read(root/(a+'.fa'),'fasta').seq)
refs={x:seq(a) for x,a in [('BCR','NM_004327.4'),('ABL1','NM_005157.6')]}
for a in ['M30829.1','M19695.1']:
 s=seq(a);print(a,len(s))
 for name,r in refs.items():
  blocks=SequenceMatcher(None,s,r,autojunk=False).get_matching_blocks()
  print(name,[(b.a,b.b,b.size) for b in blocks if b.size>=20])
