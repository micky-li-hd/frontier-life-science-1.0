import requests,concurrent.futures
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import pandas as pd,numpy as np
from scipy.spatial.distance import cdist
names=['4ZAU','6JWL','6JX0','6JX4','6JXT','6LUD','7JXM','7JXP','7JXW','7K1H']
def get(n):
 p='/app/data/raw/'+n.lower()+'.cif'
 import os
 if not os.path.exists(p):
  r=requests.get('https://files.rcsb.org/download/'+n+'.cif',timeout=90);r.raise_for_status();open(p,'wb').write(r.content)
 return n,p
for n,p in concurrent.futures.ThreadPoolExecutor(8).map(get,names):
 c=MMCIF2Dict(p)
 a=pd.DataFrame({k:c['_atom_site.'+k] for k in ['group_PDB','label_comp_id','label_atom_id','auth_seq_id','auth_asym_id','type_symbol','Cartn_x','Cartn_y','Cartn_z']})
 ca=a[(a.group_PDB=='ATOM') & (a.label_atom_id=='CA') & a.auth_seq_id.isin(['746','747','748','749','750','790','797','858'])]
 print(n,'mutations',c.get('_entity.pdbx_mutation'),'residues',list(zip(ca.auth_asym_id,ca.auth_seq_id,ca.label_comp_id)))
 print('connections',list(zip(c.get('_struct_conn.conn_type_id',[]),c.get('_struct_conn.ptnr1_auth_seq_id',[]),c.get('_struct_conn.ptnr2_label_atom_id',[]))))
