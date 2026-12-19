from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO
from scipy.spatial.distance import cdist
import requests,io,numpy as np
def seq(acc):
 r=requests.get('https://rest.uniprot.org/uniprotkb/'+acc+'.fasta',timeout=60);r.raise_for_status()
 return str(SeqIO.read(io.StringIO(r.text),'fasta').seq)
tau=seq('P10636');pde=seq('O76074')
d=MMCIF2Dict('data/raw/5O3L.cif')
s=d['_entity_poly.pdbx_seq_one_letter_code_can'][0]
print('5O3L sequence length',len(s),'exact substring MAPT',s in tau,'PDE5',s in pde)
m=next(iter(MMCIFParser(QUIET=True).get_structure('5O3L','data/raw/5O3L.cif')))
chains=list(m)
print('chains',[(c.id,len(list(c))) for c in chains])
for a,b in zip(chains,chains[1:]):
 x=[v.coord for r in a for v in r if v.element!='H'];y=[v.coord for r in b for v in r if v.element!='H']
 print(a.id,b.id,'heavy atom pairs <4A',int((cdist(x,y)<4).sum()))
d=MMCIF2Dict('data/raw/1TBF.cif')
s=''.join(d['_entity_poly.pdbx_seq_one_letter_code_can'][0].split())
from Bio.Align import PairwiseAligner
al=PairwiseAligner();al.mode='local';al.match_score=2;al.mismatch_score=-1;al.open_gap_score=-5;al.extend_gap_score=-1
print('1TBF polymer length',len(s),'PDE5 local score',al.score(s,pde),'MAPT local score',al.score(s,tau))
