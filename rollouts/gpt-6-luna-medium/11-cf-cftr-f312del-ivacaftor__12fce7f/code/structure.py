from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO
import numpy as np
from scipy.spatial.distance import cdist
ref=str(SeqIO.read('analysis/P13569.fasta','fasta').seq)
print('Reference',len(ref),'312',ref[311],ref[301:322])
for f in ['6O2P','8EIQ']:
 d=MMCIF2Dict('analysis/'+f+'.cif')
 seq=d['_entity_poly.pdbx_seq_one_letter_code_can'][0].replace('\n','')
 from Bio.Align import PairwiseAligner
 a=PairwiseAligner();a.match_score=2;a.mismatch_score=-2;a.open_gap_score=-8;a.extend_gap_score=-0.1
 al=a.align(ref,seq)[0]
 print(f, 'alignment blocks',al.aligned.tolist())
 print('differences',[(i+1,ref[i],seq[j]) for (s,e),(t,u) in zip(*al.aligned) for i,j in zip(range(s,e),range(t,u)) if ref[i]!=seq[j]])
 keys=['label_comp_id','auth_asym_id','auth_seq_id','label_atom_id','type_symbol','Cartn_x','Cartn_y','Cartn_z','label_alt_id']
 ar=list(zip(*(d['_atom_site.'+k] for k in keys)))
 ar=[r for r in ar if r[4] not in ['H','D'] and r[8] in ['.','A','?']]
 lig=[r for r in ar if r[0]=='VX7']
 prot=[r for r in ar if r[0] in ['PHE','TYR','LEU','ILE','VAL','ALA','GLY','SER','THR','ASN','GLN','ARG','LYS','ASP','GLU','TRP','CYS','MET','PRO','HIS'] and r[2]!='?']
 xyz=lambda rows: np.array([list(map(float,r[5:8])) for r in rows])
 dist=cdist(xyz(prot),xyz(lig))
 print('VX7 atoms',len(lig),'nearest residues', sorted({(r[1],r[2],r[0],round(float(dist[i].min()),2)) for i,r in enumerate(prot) if dist[i].min()<4.5},key=lambda x:int(x[1]))[:100])
 target=[i for i,r in enumerate(prot) if r[2]=='312' and r[0]=='PHE']
 print('Phe312 min distance',min((float(dist[i].min()) for i in target),default=None))
