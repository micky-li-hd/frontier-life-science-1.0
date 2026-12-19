import requests
from Bio.Align import PairwiseAligner,substitution_matrices
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
import numpy as np
seq={}
for gene,acc in [('TYK2','P29597'),('JAK1','P23458'),('JAK2','O60674'),('JAK3','P52333')]:
 j=requests.get('https://rest.uniprot.org/uniprotkb/'+acc+'.json').json()
 seq[gene]=j['sequence']['value'];print(gene,len(seq[gene]))
a=PairwiseAligner();a.mode='local';a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-10;a.extend_gap_score=-0.5
st=PDBParser(QUIET=True).get_structure('s','/app/data/raw/pdb/6NZP.pdb')[0]['A']
lig=[x for r in st if r.resname=='LB7' for x in r if x.element!='H']
prot=[x for r in st if r.id[0]==' ' for x in r if x.element!='H']
d=cdist([x.coord for x in lig],[x.coord for x in prot])
positions=sorted({prot[j].parent.id[1] for j in np.where(d.min(axis=0)<=4)[0]})
for gene in seq:
 al=a.align(seq['TYK2'][574:869],seq[gene])[0]
 indices=al.indices
 mapping={int(x)+575:int(y)+1 for x,y in zip(*indices) if x>=0 and y>=0}
 pairs=[(p,seq['TYK2'][p-1],mapping.get(p),seq[gene][mapping[p]-1] if p in mapping else '-') for p in positions]
 print(gene,'score',al.score,'identical contacts',sum(x[1]==x[3] for x in pairs),'/',len(pairs))
 print(pairs)
