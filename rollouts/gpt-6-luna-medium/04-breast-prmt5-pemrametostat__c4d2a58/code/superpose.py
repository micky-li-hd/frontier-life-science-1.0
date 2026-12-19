from Bio.PDB import MMCIFParser,Superimposer
from scipy.spatial.distance import cdist
import numpy as np
p=MMCIFParser(QUIET=True)
a=p.get_structure('drug','data/raw/9MGL.cif')[0];b=p.get_structure('substrate','data/raw/4GQB.cif')[0]
aa={r.id[1]:r for r in a['A'] if r.id[0]==' ' and 'CA' in r}
bb={r.id[1]:r for r in b['A'] if r.id[0]==' ' and 'CA' in r}
common=[i for i in sorted(aa.keys()&bb.keys()) if aa[i].resname==bb[i].resname]
print('matched CA',len(common),'range',common[0],common[-1])
sup=Superimposer();sup.set_atoms([aa[i]['CA'] for i in common],[bb[i]['CA'] for i in common]);rot,tran=sup.rotran
print('RMSD',round(sup.rms,3))
lig=[x for r in a['A'] if r.resname=='A1BLM' for x in r if x.element!='H']
for r in b['C']:
 atoms=[x for x in r if x.element!='H']
 if not atoms:continue
 xyz=np.array([x.coord for x in atoms])@rot+tran
 dist=cdist(xyz,np.array([x.coord for x in lig]))
 i,j=np.unravel_index(dist.argmin(),dist.shape)
 print('substrate',r.resname,r.id[1],'closest',atoms[i].name,lig[j].name,round(dist.min(),2),'pairs <2A',int((dist<2).sum()))
arg=next(r for r in b['C'] if r.resname=='ARG' and r.id[1]==3)
for name in ['NE','CZ','NH1','NH2']:
 xyz=arg[name].coord@rot+tran
 d=cdist([xyz],[x.coord for x in lig])[0]; j=d.argmin()
 print('substrate ARG3',name,'nearest drug',lig[j].name,round(d[j],2))
for pos in [435,444]:
 for atom in ['OE1','OE2']:
  if atom in bb[pos]:
   xyz=bb[pos][atom].coord@rot+tran
   ds=cdist([xyz],[arg[n].coord@rot+tran for n in ['NE','NH1','NH2']])[0]
   dl=cdist([aa[pos][atom].coord],[x.coord for x in lig])[0]
   print('Glu',pos,atom,'substrate guanidinium min',round(ds.min(),2),'drug min',round(dl.min(),2))
