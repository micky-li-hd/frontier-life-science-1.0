from Bio.PDB import PDBParser,Superimposer
import numpy as np
from scipy.spatial.distance import cdist
P=PDBParser(QUIET=True)
ss={f:P.get_structure(f,'/app/data/raw/'+f+'.pdb')[0] for f in ['1IEP','2HYY','2GQG']}
for f,s in ss.items():
 c=s['A']; print('\n',f)
 for n in [271,286,381,382,383]:
  r=c[n];print(n,r.resname,end='; ')
 print()
 for a,b in [(271,286),(271,381),(271,382),(286,381),(286,382)]:
  ra,rb=c[a],c[b];print('CA',a,b,round(ra['CA']-rb['CA'],2),end='; ')
 print()
 if f!='2GQG':
  lig=next(r for r in c if r.resname=='STI')
  atoms=list(lig); prot=[a for r in c if r.id[0]==' ' for a in r]
  ds=cdist([a.coord for a in atoms],[a.coord for a in prot])
  print('ligand heavy atoms',len(atoms),'protein residues within 4A',sorted(set((a.parent.resname,a.parent.id[1]) for j,a in enumerate(prot) if ds[:,j].min()<4),key=lambda x:x[1]))
  print('N/O pairs <=3.5A',[(a.name,b.parent.resname,b.parent.id[1],b.name,round(float(ds[i,j]),2)) for i,a in enumerate(atoms) for j,b in enumerate(prot) if a.element in ['N','O'] and b.element in ['N','O'] and ds[i,j]<=3.5])
ref=ss['2GQG']['A']; mob=ss['1IEP']['A']
nums=[n for n in range(240,370) if n in ref and n in mob and not (250<=n<=260 or 280<=n<=300)]
sup=Superimposer();sup.set_atoms([ref[n]['CA'] for n in nums],[mob[n]['CA'] for n in nums])
rot,tr=sup.rotran
print('aligned CA',len(nums),'RMSD',round(sup.rms,3))
for n in [381,382,383]:
 print('DFG CA shift',n,round(np.linalg.norm(mob[n]['CA'].coord@rot+tr-ref[n]['CA'].coord),2))
for f,s in ss.items():
 c=s['A']
 ctr=np.mean([c[382][a].coord for a in ['CG','CD1','CD2','CE1','CE2','CZ']],axis=0)
 print(f,'Phe382 ring center to Glu286 CD',round(np.linalg.norm(ctr-c[286]['CD'].coord),2))
