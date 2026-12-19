import gemmi,numpy as np,json
REF='3S5Y'; POCKET=[47,92,93,134,142,168,170,203,207,227,231]
PROX8=[45,46,47,48,51,52,91,92,93,94,134,135,136,141,142,143,144,145,168,169,170,171,172,202,203,206,207,227,229,230,231,232,264,266,267]
CORE=set(range(32,416))

def residue_atoms(pdb,chain):
 st=gemmi.read_structure(f'analysis/data/{pdb}.cif.gz'); ch=next(c for c in st[0] if c.name==chain)
 ca={}; heavy={}; side={}
 backbone={'N','CA','C','O','OXT'}
 for r in ch:
  if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
  n=r.seqid.num
  for a in r:
   if a.element==gemmi.Element('H'): continue
   v=np.array([a.pos.x,a.pos.y,a.pos.z])
   heavy[(n,a.name)]=v
   if a.name=='CA': ca[n]=v
   if a.name not in backbone: side[(n,a.name)]=v
 return ca,heavy,side

def kabsch(P,Q):
 pc=P.mean(0); qc=Q.mean(0); X=P-pc; Y=Q-qc
 U,S,Vt=np.linalg.svd(X.T@Y); d=np.sign(np.linalg.det(U@Vt)); D=np.diag([1,1,d])
 R=U@D@Vt; return R,qc-pc@R

def rmsd_after(P,Q,R,t):
 A=P@R+t; return float(np.sqrt(np.mean(np.sum((A-Q)**2,axis=1))))
refca,refheavy,refside=residue_atoms(REF,'A')
rows=[]
for pdb,chains in [('3S5Y',['B']),('3TV8',['A','B']),('3S5Z',['A','B']),('3GXP',['A','B']),('3HG5',['A','B']),('3HG2',['A','B']),('3GXN',['A','B'])]:
 for chain in chains:
  ca,heavy,side=residue_atoms(pdb,chain)
  common=sorted(CORE&set(refca)&set(ca))
  P=np.array([ca[i] for i in common]); Q=np.array([refca[i] for i in common]); R,t=kabsch(P,Q)
  global_r=rmsd_after(P,Q,R,t)
  pm=[i for i in common if i in PROX8]
  pp=np.array([ca[i] for i in pm]); qq=np.array([refca[i] for i in pm]); Rp,tp=kabsch(pp,qq)
  pocket_ca=rmsd_after(pp,qq,Rp,tp)
  # side chain heavy atoms at first shell, after local pocket CA fit
  keys=sorted(k for k in set(refside)&set(side) if k[0] in POCKET)
  Ps=np.array([side[k] for k in keys]); Qs=np.array([refside[k] for k in keys])
  side_r=rmsd_after(Ps,Qs,Rp,tp)
  per={}
  for n in POCKET:
   ks=[k for k in keys if k[0]==n]
   if ks:
    p=np.array([side[k] for k in ks]); q=np.array([refside[k] for k in ks]); per[n]=rmsd_after(p,q,Rp,tp)
  row={'pdb':pdb,'chain':chain,'n_core_ca':len(common),'core_ca_rmsd':global_r,'pocket8_ca_localfit_rmsd':pocket_ca,'firstshell_sidechain_rmsd':side_r,'sidechain_atoms':len(keys),'per_residue_sidechain_rmsd':per}
  rows.append(row)
  top=sorted(per.items(),key=lambda z:-z[1])[:3]
  print(f'{pdb} {chain}: core CA={global_r:.3f} A ({len(common)}), pocket8 CA local={pocket_ca:.3f}, first-shell side-chain heavy={side_r:.3f} ({len(keys)} atoms), top side changes '+', '.join(f'{n}:{v:.2f}' for n,v in top))
json.dump(rows,open('analysis/out/conformation_detailed.json','w'),indent=2)
