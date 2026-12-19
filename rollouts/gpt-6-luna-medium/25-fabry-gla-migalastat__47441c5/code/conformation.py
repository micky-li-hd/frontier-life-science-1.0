exec(open('analysis/structure.py').read().split("for i,lig in")[0])
from Bio.PDB.vectors import calc_dihedral
for i in ['1R46','3GXN','3S5Y','3TV8','4DO5']:
 m=load(i); c=m['A']; lig=[r for r in c if r.resname=='DGJ']
 print(i,'protein atoms',sum(len(r) for r in protein(c).values()),'DGJ',[(a.get_name(),round(a.occupancy,2),round(a.bfactor,1)) for r in lig for a in r][:12])
def fit(i,j):
 a=protein(load(i)['A']);b=protein(load(j)['A'])
 ns=sorted(n for n in a.keys()&b.keys() if n<=429 and a[n].resname==b[n].resname)
 s=Superimposer();s.set_atoms([a[n]['CA'] for n in ns],[b[n]['CA'] for n in ns]);R,t=s.rotran
 pocket=[47,92,93,134,142,168,170,203,207,227,231]
 print(i,j,'n',len(ns),'rms',round(s.rms,3))
 for n in pocket:
  if n not in ns:continue
  names=sorted(set(a[n].child_dict)&set(b[n].child_dict)-{'N','CA','C','O'})
  if names:
   ds=[np.linalg.norm(a[n][x].coord-(b[n][x].coord@R+t)) for x in names]
   print(n,a[n].resname,'sidechain RMS',round(float(np.sqrt(np.mean(np.square(ds)))),2),end='; ')
 print()
fit('1R46','3GXN')
fit('1R46','3S5Y')
fit('3GXN','3S5Y')
