import json
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
p=MMCIFParser(QUIET=True)
s=p.get_structure('s','/app/data/raw/6UMG.cif')[0]
refs=json.load(open('/app/data/raw/erenumab_sequences.json'))
d=MMCIF2Dict('/app/data/raw/6UMG.cif')
print('method',d['_exptl.method'],'resolution',d['_refine.ls_d_res_high'])
for ch,idx in [('H',0),('h',0),('L',2),('l',2)]:
 q=''.join(seq1(r.resname) for r in s[ch] if r.id[0]==' ')
 ref=refs[idx]; n=0
 for a,b in zip(q,ref):
  if a!=b:break
  n+=1
 print(ch,'observed',len(q),'exact prefix',n,'first 100 matches',sum(a==b for a,b in zip(q[:100],ref[:100])))
lig=p.get_structure('l','/app/data/raw/6E3Y.cif')[0]
q=''.join(seq1(r.resname) for r in lig['P'] if r.id[0]==' ')
motif='ACDTATCVTHRLAGLLSRSGGVVKNNFVPTNVGSKAF'
import glob
dlig=MMCIF2Dict('/app/data/raw/6E3Y.cif')
canonical=next(v for k,v in zip(dlig['_entity_poly.pdbx_strand_id'],dlig['_entity_poly.pdbx_seq_one_letter_code_can']) if k=='P')
print('CALCA motif in P entity',motif in ''.join(canonical.split()),'in CALCA translations',[(f,motif in open(f).read()) for f in glob.glob('/app/data/raw/CALCA_*.txt')])
