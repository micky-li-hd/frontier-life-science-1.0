from Bio.PDB import MMCIFParser,Superimposer
from Bio.Align import PairwiseAligner,substitution_matrices
from scipy.spatial.distance import cdist
import requests,numpy as np
seq=lambda a:requests.get('https://rest.uniprot.org/uniprotkb/'+a+'.json').json()['sequence']['value']
a,b=seq('P31639'),seq('P13866')
al=PairwiseAligner();al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-.5
z=al.align(a,b)[0];mp={int(i)+1:int(j)+1 for i,j in zip(*z.indices) if i>=0 and j>=0}
parse=lambda p:MMCIFParser(QUIET=True).get_structure(p,'/app/analysis/'+p+'.cif')
m,n=parse('8HEZ'),parse('7WMV'); c=m[0]['A'];e=n[0]['A']
sites=[75,79,80,83,84,87,95,98,99,102,157,286,287,290,291,321,453,454,457,526]
pairs=[(i,mp[i]) for i in sites if i in c and mp.get(i) in e and 'CA' in c[i] and 'CA' in e[mp[i]]]
print('residue checks',[(i,c[i].resname,j,e[j].resname) for i,j in pairs])
s=Superimposer();s.set_atoms([c[i]['CA'] for i,j in pairs],[e[j]['CA'] for i,j in pairs])
rot,tr=s.rotran
lig=[x for x in m.get_atoms() if x.get_parent().resname=='LE6']
prot=[x for x in e.get_atoms() if x.get_parent().id[0]==' ' and x.element!='H']
d=cdist([x.coord for x in lig],np.array([x.coord for x in prot])@rot+tr)
print('local CA RMSD',s.rms,'atoms',len(lig),'min',d.min(),'ligand atoms with protein distance <2A',sum(d.min(axis=1)<2))
print('closest residues',sorted({(prot[j].get_parent().id[1],prot[j].get_parent().resname) for j in np.where((d<2).any(axis=0))[0]}))
