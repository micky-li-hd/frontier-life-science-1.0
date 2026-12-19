from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.Align import PairwiseAligner
import numpy as np, pandas as pd
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def rs(c): return [r for r in c if is_aa(r)]
def seq(c): return ''.join(AA3.get(r.resname,'X') for r in rs(c))
ref=PDBParser(QUIET=True).get_structure('ref','data/raw/rcsb/4OGY.pdb')[0]['A']
st=PDBParser(QUIET=True).get_structure('5f8t','data/raw/rcsb/5F8T.pdb')[0]
ag=st['A']; pep=st['P']
al=PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-10; al.extend_gap_score=-.5
a=al.align(seq(ref),seq(ag))[0]
mp={}
for (s1,e1),(s2,e2) in zip(*a.aligned):
 for i,j in zip(range(s1,e1),range(s2,e2)):
  mp[rs(ag)[j].id[1]]=rs(ref)[i].id[1]
contacts={}
for ar in rs(ag):
 for pr in rs(pep):
  dmin=999
  for a1 in ar:
   if a1.element=='H': continue
   for a2 in pr:
    if a2.element=='H': continue
    dmin=min(dmin,float(np.linalg.norm(a1.coord-a2.coord)))
  if dmin<=4.5: contacts[ar.id[1]]=dmin
mapped={mp[p]:d for p,d in contacts.items() if p in mp}
epi=set(pd.read_csv('analysis/tables/interface_residue_pairs_4OGY_A_HL.tsv',sep='\t').query('min_distance <= 4.5').antigen_res)
print('5F8T peptide-contact residues <=4.5A:',len(contacts))
print('5F8T mapped UniProt positions:',sorted(mapped))
print('4OGY-A extended epitope:',len(epi))
print('intersection:',len(set(mapped)&epi),sorted(set(mapped)&epi))
print('peptide contacts not antibody epitope:',sorted(set(mapped)-epi))
rows=[dict(uniprot_pos=p,min_peptide_distance=round(d,3),in_4ogy_epitope=p in epi) for p,d in sorted(mapped.items())]
pd.DataFrame(rows).to_csv('analysis/tables/5f8t_peptide_contacts_mapped.tsv',sep='\t',index=False)
