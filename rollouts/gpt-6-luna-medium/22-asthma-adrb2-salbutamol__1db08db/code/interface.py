from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.Polypeptide import is_aa
for p in ['7DHI','7DHR']:
 s=MMCIFParser(QUIET=True).get_structure(p,'data/raw/'+p+'.cif')
 def atoms(chain):
  return [a for r in s[0][chain] if is_aa(r) for a in r if a.element not in ('H','D')]
 target=atoms('A'); ns=NeighborSearch(target); pairs=set()
 for a in atoms('R'):
  for b in ns.search(a.coord,4.5):
   pairs.add((a.parent.id[1],b.parent.id[1]))
 print(p,'receptor to Gs alpha residue pairs within 4.5 A',len(pairs),'receptor residues',len(set(x for x,y in pairs)))
