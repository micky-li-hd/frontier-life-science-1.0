import requests,numpy as np
from Bio.PDB import PDBParser,Superimposer
from Bio.Align import PairwiseAligner,substitution_matrices
from scipy.spatial.distance import cdist
seq={}
for gene,acc in [('TYK2','P29597'),('JAK1','P23458'),('JAK2','O60674')]:
 seq[gene]=requests.get('https://rest.uniprot.org/uniprotkb/'+acc+'.json').json()['sequence']['value']
align=PairwiseAligner();align.mode='local';align.substitution_matrix=substitution_matrices.load('BLOSUM62');align.open_gap_score=-10;align.extend_gap_score=-.5
def chain(p,c):return PDBParser(QUIET=True).get_structure('s','/app/data/raw/pdb/'+p+'.pdb')[0][c]
ref=chain('6NZP','A')
lig=np.array([a.coord for r in ref if r.resname=='LB7' for a in r if a.element!='H'])
near=[r.id[1] for r in ref if r.id[0]==' ' and 'CA' in r and min(cdist([a.coord for a in r if a.element!='H'],lig).ravel())<=8]
for gene,p,c in [('TYK2','6NZP','B'),('JAK1','4L00','A'),('JAK2','4FVP','A')]:
 target=chain(p,c)
 al=align.align(seq['TYK2'][574:869],seq[gene])[0]
 mp={int(x)+575:int(y)+1 for x,y in zip(*al.indices) if x>=0 and y>=0}
 pp=[i for i in near if (' ',i,' ') in ref and i in mp and (' ',mp[i],' ') in target and 'CA' in target[(' ',mp[i],' ')]]
 fixed=[target[(' ',mp[i],' ')]['CA'] for i in pp];moving=[ref[(' ',i,' ')]['CA'] for i in pp]
 sup=Superimposer();sup.set_atoms(fixed,moving)
 rot,tr=sup.rotran
 moved=lig@rot+tr
 atoms=[a for r in target if r.id[0]==' ' for a in r if a.element!='H']
 dist=cdist(moved,[a.coord for a in atoms])
 print(gene,'CA',len(pp),'RMSD',round(sup.rms,3),'min distance',round(float(dist.min()),3),'lig atoms within 2A',int((dist.min(axis=1)<2).sum()),'within 4A',int((dist.min(axis=1)<4).sum()))
