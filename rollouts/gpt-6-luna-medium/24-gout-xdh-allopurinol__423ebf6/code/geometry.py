import numpy as np, pathlib, requests
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import Align
from Bio.Align import substitution_matrices
from scipy.spatial.distance import cdist
human=''.join(requests.get('https://rest.uniprot.org/uniprotkb/P47989.fasta').text.splitlines()[1:])
pathlib.Path('/app/analysis/human.fasta').write_text('>P47989\n'+human+'\n')
aligner=Align.PairwiseAligner(mode='local', substitution_matrix=substitution_matrices.load('BLOSUM62'), open_gap_score=-11,extend_gap_score=-1)
for pdb in ['8J79','1JRP','3NVY']:
 d=MMCIF2Dict('/app/analysis/'+pdb+'.cif')
 print('\n',pdb)
 seqs=d.get('_entity_poly.pdbx_seq_one_letter_code_can',[])
 for seq in seqs:
  seq=''.join(seq.split())
  if len(seq)<500: continue
  a=aligner.align(human,seq)[0]
  print('sequence lengths',len(human),len(seq),'aligned identities',a.counts().identities,'aligned pairs',sum(e-s for s,e in a.aligned[0]),'score',a.score)
 keys=['group_PDB','label_comp_id','label_atom_id','auth_asym_id','auth_seq_id','Cartn_x','Cartn_y','Cartn_z','type_symbol','occupancy','B_iso_or_equiv']
 rows=list(zip(*(d['_atom_site.'+k] for k in keys)))
 xyz=lambda a: np.array([[float(r[i]) for i in (5,6,7)] for r in a])
 mo=[r for r in rows if r[8].upper()=='MO']
 lig='QUE' if pdb=='3NVY' else '141'
 ids=sorted(set((r[3],r[4]) for r in rows if r[1]==lig))
 for ch,num in ids:
  l=[r for r in rows if r[1]==lig and r[3:5]==(ch,num)]
  ds=cdist(xyz(l),xyz(mo)); i,j=np.unravel_index(ds.argmin(),ds.shape)
  print('ligand',ch,num,'atoms',len(l),'nearest Mo',l[i][2],mo[j][3],round(float(ds[i,j]),3),'occupancy',sorted(set(r[9] for r in l)),'B mean',round(np.mean([float(r[10]) for r in l]),1))
  protein=[r for r in rows if r[0]=='ATOM' and r[8] not in ['H','D']]
  ds2=cdist(xyz(l),xyz(protein)); inds=np.where(ds2.min(axis=0)<4)[0]
  print('protein residues <4A',sorted(set((protein[k][3],protein[k][4],protein[k][1]) for k in inds)))
