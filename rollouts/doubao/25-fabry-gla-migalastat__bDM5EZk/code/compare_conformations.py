import gemmi,numpy as np,json,itertools
from pathlib import Path
REF='3S5Y'; ref_chain='A'
structures={'3S5Y':'DGJ-bound (2.105 A)','3TV8':'DGJ-bound (2.639 A)','3S5Z':'galactose-bound (2.001 A)','3GXP':'galactose-bound (2.20 A)','3HG5':'product-bound (2.30 A)','3HG2':'empty active site chain A/B (2.30 A)','3GXN':'apo (3.01 A)'}

def coords(pdb):
 st=gemmi.read_structure(f'analysis/data/{pdb}.cif.gz'); out={}
 for ch in st[0]:
  d={}
  for r in ch:
   if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
   ca=next((a for a in r if a.name=='CA'),None)
   if ca: d[r.seqid.num]=np.array([ca.pos.x,ca.pos.y,ca.pos.z])
  if d: out[ch.name]=d
 return out

def kabsch(P,Q):
 # find R,t mapping P to Q; P,Q Nx3
 pc=P.mean(0); qc=Q.mean(0); X=P-pc; Y=Q-qc
 U,S,Vt=np.linalg.svd(X.T@Y)
 d=np.sign(np.linalg.det(U@Vt)); D=np.diag([1,1,d])
 R=U@D@Vt; t=qc-pc@R
 return R,t

ref=coords(REF)[ref_chain]
pocket=[47,92,93,134,142,168,170,203,207,227,231]
prox8=[45,46,47,48,51,52,91,92,93,94,134,135,136,141,142,143,144,145,168,169,170,171,172,202,203,206,207,227,229,230,231,232,264,266,267]
rows=[]
for pdb,desc in structures.items():
 for chain,c in coords(pdb).items():
  common=sorted(set(ref)&set(c))
  P=np.array([c[i] for i in common]); Q=np.array([ref[i] for i in common])
  R,t=kabsch(P,Q); aligned=P@R+t
  disp=np.linalg.norm(aligned-Q,axis=1)
  # pocket RMSD after global fit
  pm=[j for j,i in enumerate(common) if i in prox8]
  fm=[j for j,i in enumerate(common) if i in pocket]
  # local pocket fit
  Pl=P[pm]; Ql=Q[pm]; Rl,tl=kabsch(Pl,Ql); al=Pl@Rl+tl
  local=np.sqrt(np.mean(np.sum((al-Ql)**2,axis=1)))
  row={'pdb':pdb,'chain':chain,'description':desc,'n_ca':len(common),'global_rmsd':float(np.sqrt(np.mean(disp**2))),'pocket8_globalfit_rmsd':float(np.sqrt(np.mean(np.sum((aligned[pm]-Q[pm])**2,axis=1)))),'firstshell_globalfit_rmsd':float(np.sqrt(np.mean(np.sum((aligned[fm]-Q[fm])**2,axis=1)))),'pocket8_localfit_rmsd':float(local),'max_ca_displacement':float(disp.max()),'max_res':int(common[int(disp.argmax())])}
  rows.append(row)
  print(f"{pdb} {chain}: N={len(common)} global={row['global_rmsd']:.3f} A, pocket8(global fit)={row['pocket8_globalfit_rmsd']:.3f}, firstshell={row['firstshell_globalfit_rmsd']:.3f}, pocket8(local fit)={local:.3f}, max={row['max_ca_displacement']:.2f} at {row['max_res']}")
json.dump(rows,open('analysis/out/conformation_rmsd.json','w'),indent=2)

# Apo-apo baseline between chains/structures and DGJ-DGJ, same procedure
def rmsd_pair(p1,c1,p2,c2,subset=None):
 a=coords(p1)[c1]; b=coords(p2)[c2]; common=sorted(set(a)&set(b))
 if subset is not None: common=[i for i in common if i in subset]
 P=np.array([a[i] for i in common]); Q=np.array([b[i] for i in common]); R,t=kabsch(P,Q); al=P@R+t
 return float(np.sqrt(np.mean(np.sum((al-Q)**2,axis=1))))
print('\nPairwise global / pocket8 RMSDs')
pairs=[('3S5Y','A','3S5Y','B'),('3S5Y','A','3TV8','A'),('3HG2','A','3HG2','B'),('3GXN','A','3GXN','B'),('3S5Y','A','3HG2','A'),('3S5Y','A','3HG2','B'),('3S5Y','A','3GXN','A'),('3S5Y','A','3GXN','B'),('3S5Y','A','3S5Z','A'),('3S5Y','A','3S5Z','B'),('3S5Y','A','3GXP','A')]
for p1,c1,p2,c2 in pairs:
 print(f'{p1}{c1}-{p2}{c2}: global {rmsd_pair(p1,c1,p2,c2):.3f}; pocket8 {rmsd_pair(p1,c1,p2,c2,set(prox8)):.3f}')
