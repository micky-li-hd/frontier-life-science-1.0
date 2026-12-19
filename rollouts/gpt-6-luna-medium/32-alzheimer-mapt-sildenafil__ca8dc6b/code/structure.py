import requests,os
from Bio.PDB import PDBParser
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio import SeqIO
from scipy.spatial.distance import cdist
import numpy as np,io,json
def get(u):
 r=requests.get(u,timeout=60);r.raise_for_status();return r
seq=str(SeqIO.read(io.StringIO(get('https://rest.uniprot.org/uniprotkb/P10636.fasta').text),'fasta').seq)
print('MAPT length',len(seq))
align=PairwiseAligner();align.mode='local';align.substitution_matrix=substitution_matrices.load('BLOSUM62');align.open_gap_score=-11;align.extend_gap_score=-1
for p in ['10OZ','1TBF','1UDT','1XOS','2H42','3JWQ']:
 raw=get('https://files.rcsb.org/download/'+p+'.pdb').text
 open('data/raw/'+p+'.pdb','w').write(raw)
 st=PDBParser(QUIET=True).get_structure(p,io.StringIO(raw)); model=next(iter(st))
 lig=[a for c in model for r in c if r.resname=='VIA' for a in r if a.element!='H']
 ent=get('https://data.rcsb.org/rest/v1/core/entry/'+p).json()['rcsb_entry_container_identifiers']['polymer_entity_ids']
 print(p,'lig atoms',len(lig))
 for e in ent:
  j=get('https://data.rcsb.org/rest/v1/core/polymer_entity/'+p+'/'+e).json()
  ids=j['rcsb_polymer_entity_container_identifiers']; seq2=j['entity_poly']['pdbx_seq_one_letter_code_can'].replace('\n','')
  ids2=ids.get('uniprot_ids',[])
  score=align.score(seq,seq2)
  chains=ids.get('auth_asym_ids',[])
  contacts=0
  for c in model:
   if c.id not in chains:continue
   atoms=[a for r in c if r.id[0]==' ' for a in r if a.element!='H']
   if atoms and lig:contacts+=int((cdist([a.coord for a in atoms],[a.coord for a in lig])<4).sum())
  print(' ',chains,ids2,'length',len(seq2),'MAPT local score',score,'protein-ligand atom pairs <4A',contacts)
