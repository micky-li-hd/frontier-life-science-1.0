import pandas as pd,numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
import requests
print('PubChem',requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/osimertinib/property/InChIKey/JSON').json())
print('RCSB component', [l.strip() for l in open('/app/data/raw/YY3.cif') if 'DUYJMQ' in l])
for n in ['4zau','6jwl']:
 c=MMCIF2Dict('/app/data/raw/'+n+'.cif')
 print(n,'resolution',c.get('_refine.ls_d_res_high'),'method',c.get('_exptl.method'))
 a=pd.DataFrame({k:c['_atom_site.'+k] for k in ['group_PDB','label_comp_id','label_atom_id','auth_seq_id','auth_asym_id','type_symbol','Cartn_x','Cartn_y','Cartn_z']})
 xyz=a[['Cartn_x','Cartn_y','Cartn_z']].astype(float).to_numpy()
 l=a.index[(a.label_comp_id=='YY3')&(a.label_atom_id=='C9')&(a.auth_asym_id=='A')]
 s=a.index[(a.group_PDB=='ATOM')&(a.label_comp_id=='CYS')&(a.label_atom_id=='SG')&(a.auth_seq_id=='797')&(a.auth_asym_id=='A')]
 if len(l) and len(s): print('chain A C9-SG distance',cdist(xyz[l],xyz[s]).min())
 print('covalent connections',sum(x=='covale' for x in c.get('_struct_conn.conn_type_id',[])))
d=pd.read_csv('/app/analysis/tables/drug_join.csv')
print('selected mutant drug values')
print(d[d.cancer_type_detail.eq('Lung Adenocarcinoma') & d.group.isin(['L858R','E746_A750del'])][['model_name','group','LN_IC50']].to_string(index=False))
