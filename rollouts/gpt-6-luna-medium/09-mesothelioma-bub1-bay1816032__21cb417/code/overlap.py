from Bio.PDB import MMCIFParser,Superimposer
from scipy.spatial.distance import cdist
import numpy as np
p=MMCIFParser(QUIET=True)
a=p.get_structure('a','/app/data/raw/6f7b.cif')[0]
b=p.get_structure('b','/app/data/raw/4r8q.cif')[0]
print('chains',list(a),list(b) if False else [c.id for c in b])
ca=a['A']; cb=b['A']
pairs=[(ca[r.id]['CA'],r['CA']) for r in cb if r.id[0]==' ' and r.id in ca and 'CA' in r and 'CA' in ca[r.id] and r.resname==ca[r.id].resname and 800<=r.id[1]<=950]
s=Superimposer();s.set_atoms([x for x,y in pairs],[y for x,y in pairs]);print('aligned CA',len(pairs),'RMSD',s.rms)
l=[a for r in ca if r.resname=='CVQ' for a in r if a.element!='H']
n=[a for r in cb if r.resname=='ADP' for a in r if a.element!='H']
rot,tran=s.rotran
D=cdist([x.coord for x in l],np.array([x.coord for x in n])@rot+tran)
print('CVQ atoms',len(l),'ADP atoms',len(n),'minimum distance',D.min(),'pairs <2A',int((D<2).sum()),'CVQ atoms within 2A of ADP',int((D.min(axis=1)<2).sum()))
