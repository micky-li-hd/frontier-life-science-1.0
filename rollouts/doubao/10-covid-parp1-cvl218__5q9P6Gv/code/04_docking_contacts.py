from pathlib import Path
import json, math
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
ROOT=Path('/app'); IN=ROOT/'analysis/docking/inputs'; RES=ROOT/'analysis/docking/results'; OUT=ROOT/'analysis/tables'

def parse_pdb_atoms(path, pdbqt=False, first_model=True):
 atoms=[]; in_model=True
 for line in open(path):
  if line.startswith('MODEL'):
   in_model=True
   if first_model and len(atoms)>0: break
   continue
  if first_model and line.startswith('ENDMDL') and atoms: break
  if not (line.startswith('ATOM') or line.startswith('HETATM')): continue
  if pdbqt and line[17:20].strip()=='UNL':
   name=line[12:16].strip(); resn='UNL'; chain='L'; resi=1
  elif not pdbqt and line[21]=='A':
   name=line[12:16].strip(); resn=line[17:20].strip(); chain=line[21]; resi=int(line[22:26])
  else: continue
  if name.startswith('H'): continue
  xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])
  atoms.append({'name':name,'resn':resn,'chain':chain,'resi':resi,'xyz':xyz})
 return atoms
receptor=parse_pdb_atoms(IN/'PARP1_7KK4_chainA.pdb')
rec_xyz=np.array([a['xyz'] for a in receptor]); tree=cKDTree(rec_xyz)
allout={}
for lig in ['CVL218','olaparib']:
 atoms=parse_pdb_atoms(RES/f'{lig}_poses.pdbqt',pdbqt=True)
 lig_xyz=np.array([a['xyz'] for a in atoms])
 dist,idx=tree.query(lig_xyz,k=20)
 residue_best={}; pairs=[]
 for i in range(len(atoms)):
  for d,j in zip(dist[i],idx[i]):
   if d>4.5: continue
   r=receptor[j]; key=(r['resi'],r['resn'])
   residue_best[key]=min(residue_best.get(key,999),float(d))
   if d<=3.6 and atoms[i]['name'] in ['N','O','F'] and r['name'] in ['N','O','OG','OG1','OD1','OD2','OE1','OE2','NZ','NH1','NH2','ND1','NE2']:
    pairs.append({'lig_atom':atoms[i]['name'],'receptor_resi':r['resi'],'receptor_resn':r['resn'],'receptor_atom':r['name'],'distance':float(d)})
 contacts=[{'resi':k[0],'resn':k[1],'min_distance':v} for k,v in residue_best.items() if v<=4.0]
 contacts=sorted(contacts,key=lambda x:x['min_distance'])
 pairs=sorted(pairs,key=lambda x:x['distance'])
 pd.DataFrame(contacts).to_csv(OUT/f'{lig}_best_pose_contacts.csv',index=False)
 pd.DataFrame(pairs).to_csv(OUT/f'{lig}_best_pose_polar_pairs.csv',index=False)
 scores=[float(l.split()[1]) for l in open(RES/f'{lig}_vina.log') if len(l.split())>=4 and l.split()[0].isdigit()]
 allout[lig]={'n_ligand_heavy_atoms':len(atoms),'contacts_within_4A':contacts,'polar_pairs_within_3p6A':pairs[:30],'best_score':scores[0] if scores else None}
 print('\n',lig,'heavy',len(atoms),'best',allout[lig]['best_score'])
 print('contacts',[(x['resn']+str(x['resi']),round(x['min_distance'],2)) for x in contacts])
 print('polar pairs',[(x['lig_atom'],x['receptor_resn']+str(x['receptor_resi'])+':'+x['receptor_atom'],round(x['distance'],2)) for x in pairs[:20]])
(ROOT/'analysis/logs/docking_contacts.json').write_text(json.dumps(allout,indent=2))
