import requests
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.PDB import PDBParser,NeighborSearch
from Bio.SeqUtils import seq1
ids=['P29597','P23458','O60674','P52333']
seq={}
for i in ids:
 r=requests.get('https://rest.uniprot.org/uniprotkb/'+i+'.fasta',timeout=25);r.raise_for_status()
 open('/app/data/raw/'+i+'.fasta','w').write(r.text)
 seq[i]=''.join(r.text.splitlines()[1:])
m=PDBParser(QUIET=True).get_structure('x','/app/data/raw/6NZP.pdb')[0]['A']
lig=[a for r in m if r.resname=='LB7' for a in r if a.element!='H']
ns=NeighborSearch([a for r in m if r.id[0]==' ' for a in r if a.element!='H'])
res=sorted({a.get_parent().id[1] for l in lig for a in ns.search(l.coord,4)})
al=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-0.5)
for i in ids[1:]:
 a=al.align(seq[ids[0]],seq[i])[0]
 mapping={}
 for (x,y),(u,v) in zip(a.aligned[0],a.aligned[1]):
  for j,k in zip(range(x,y),range(u,v)): mapping[j+1]=(k+1,seq[i][k])
 pairs=[(n,seq[ids[0]][n-1],mapping.get(n)) for n in res if n<=len(seq[ids[0]])]
 print(i,'contact residues identical',sum(z is not None and x==z[1] for n,x,z in pairs),'of',len(pairs));print(pairs)
