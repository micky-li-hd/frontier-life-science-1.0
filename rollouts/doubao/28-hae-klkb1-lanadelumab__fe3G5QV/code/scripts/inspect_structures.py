from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
for pdb in ['4OGX','4OGY']:
 s=PDBParser(QUIET=True).get_structure(pdb,f'data/raw/rcsb/{pdb}.pdb')[0]
 print('\n',pdb)
 for ch in s:
  rs=[r for r in ch if is_aa(r,standard=True)]
  if not rs: continue
  missing=[]
  print('chain',ch.id,'n',len(rs),'range',rs[0].id[1],rs[-1].id[1], 'hetero',sum(1 for r in ch if r.id[0]!=' '))
  seq=''.join({'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}.get(r.resname,'X') for r in rs)
  print(seq[:80]+'...'+seq[-40:])
