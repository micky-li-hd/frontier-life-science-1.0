import numpy as np
from scipy.spatial.distance import cdist
for pdb,files in [('2F1G.pdb',['GNF_crystal.pdbqt','riluzole_123_ex32.out.pdbqt','isomer_123_ex32.out.pdbqt']),('3N4C.pdb',['second/EF3_crystal.pdbqt','second/riluzole_123.out.pdbqt','second/isomer_123.out.pdbqt'])]:
 lines=[l for l in open(pdb) if l.startswith('ATOM  ') and l[21]=='A' and l[16] in ' A' and l[76:78].strip()!='H']
 r=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in lines])
 for f in files:
  ll=[l for l in open(f).read().split('ENDMDL')[0].splitlines() if l.startswith('ATOM') and l[77:79].strip()!='H']
  x=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in ll])
  d=cdist(x,r)
  sg=[i for i,l in enumerate(lines) if l[17:20]=='CYS' and l[22:26].strip()=='25' and l[12:16].strip()=='SG']
  his=[i for i,l in enumerate(lines) if l[17:20]=='HIS' and l[22:26].strip()=='164' and l[12:16].strip() in ['ND1','NE2']]
  print(f,'Cys25 SG',round(d[:,sg].min(),2),'His164 N',round(d[:,his].min(),2),'residues within 4A',sorted(set(l[17:26].strip() for i,l in enumerate(lines) if d[:,i].min()<4)))
