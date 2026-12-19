import requests, pathlib, collections, numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
for pdb in ['8J79','1JRP','3NVY']:
 path=pathlib.Path('/app/analysis/'+pdb+'.cif')
 if not path.exists():
  r=requests.get('https://files.rcsb.org/download/'+pdb+'.cif',timeout=90);r.raise_for_status();path.write_bytes(r.content)
 d=MMCIF2Dict(str(path)); keys=['group_PDB','label_comp_id','label_atom_id','auth_asym_id','auth_seq_id','Cartn_x','Cartn_y','Cartn_z','type_symbol']
 rows=list(zip(*(d['_atom_site.'+k] for k in keys)))
 print('\n',pdb,'hetero',collections.Counter(r[1] for r in rows if r[0]=='HETATM'))
 for res in sorted(set(r[1] for r in rows if r[0]=='HETATM')-{'HOH'}):
  atoms=[r for r in rows if r[1]==res]; metals=[r for r in rows if r[8].upper()=='MO']
  if not metals:
   metals=[r for r in rows if r[1] in ['MOS','MTE'] and r[8].upper()=='MO']
  if len(atoms)>100 or not metals: continue
  xyz=lambda a: np.array([[float(r[i]) for i in (5,6,7)] for r in a])
  ds=cdist(xyz(atoms),xyz(metals))
  i,j=np.unravel_index(ds.argmin(),ds.shape)
  print(res,'nearest Mo',round(float(ds[i,j]),3), 'atom',atoms[i][2], 'chain',atoms[i][3])
