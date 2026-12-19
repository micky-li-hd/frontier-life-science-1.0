import gemmi,numpy as np,pandas as pd,json
from scipy.spatial import cKDTree
m=pd.read_csv('/app/analysis/tables/sglt2_to_sglt1_alignment_map.tsv',sep='\t')
map1to2={int(r.sglt1_resnum):int(r.sglt2_resnum) for r in m.itertuples() if pd.notna(r.sglt1_resnum)}
j=json.load(open('/app/data/raw/uniprot/P31639.json'))
tm=[(f['location']['start']['value'],f['location']['end']['value']) for f in j['features'] if f['type']=='Transmembrane']
def istm(i): return any(a<=i<=b for a,b in tm)
def read(pdb):
 st=gemmi.read_structure(f'/app/data/raw/rcsb/{pdb}.cif'); model=st[0]
 chains=[]
 for ch in model:
  n=sum(1 for r in ch if gemmi.find_tabulated_residue(r.name).is_amino_acid())
  chains.append((n,ch))
 ch=max(chains,key=lambda x:x[0])[1]
 ca={}; atoms=[]
 for r in ch:
  if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
  i=r.seqid.num
  if pdb in ['7WMV','7YNI','7SL8','7SLA']:
   i=map1to2.get(i)
   if i is None: continue
  caatom=r.find_atom('CA','*')
  if caatom and i not in ca: ca[i]=np.array([caatom.pos.x,caatom.pos.y,caatom.pos.z])
  for a in r:
   if a.element.name!='H': atoms.append([a.pos.x,a.pos.y,a.pos.z])
 return ca,np.array(atoms)
C={}; A={}
for p in ['8HEZ','7VSI','7YNJ','7YNK','9KKW','7WMV','7YNI']:
 C[p],A[p]=read(p)
ref='8HEZ'; center=np.array([66.8592,66.8618])
# Kabsch mapping ref P to other Q, then inverse-map other atoms to ref frame
transforms={ref:(np.eye(3),np.zeros(3))}
ids0=sorted(set(C[ref])&set(C['7YNK']))
tmids=[i for i in ids0 if istm(i)]
P0=np.array([C[ref][i] for i in tmids]); Pm=P0.mean(0); Pc=P0-Pm
for p in C:
 if p==ref: continue
 ids=[i for i in tmids if i in C[p]]
 P=np.array([C[ref][i] for i in ids]); Q=np.array([C[p][i] for i in ids])
 Pm=P.mean(0); Qm=Q.mean(0); Pc=P-Pm; Qc=Q-Qm
 U,S,Vt=np.linalg.svd(Pc.T@Qc); d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d]); R=Vt.T@D@U.T
 # P@R.T ~ Q; map Q to P with Q@R + (Pm-Qm@R)
 shift=Pm-Qm@R
 transforms[p]=(R,shift)
 Qfit=(Q-Qm)@R+Pm
 rmsd=np.sqrt(np.mean(np.sum((Qfit-P)**2,axis=1)))
 print('fit',p,'n',len(ids),'rmsd',rmsd)
# grid for central channel
xs=np.arange(-10,10.01,.75); ys=np.arange(-10,10.01,.75)
xy=[]
for dx in xs:
 for dy in ys:
  if dx*dx+dy*dy<=100: xy.append([center[0]+dx,center[1]+dy])
xy=np.array(xy)
profiles=[]
for p,atoms in A.items():
 R,shift=transforms[p]; X=atoms@R+shift; tree=cKDTree(X)
 print('\nPROFILE',p)
 for z in range(45,101,3):
  pts=np.column_stack([xy,np.full(len(xy),z)])
  d,_=tree.query(pts,k=1)
  # maximize clearance, but require central-ish path; report max and median top decile
  mx=d.max(); q90=np.quantile(d,.9)
  profiles.append({'pdb':p,'z':z,'max_clearance_A':mx,'q90_clearance_A':q90})
  print(z,f'max {mx:.2f} q90 {q90:.2f}')
pd.DataFrame(profiles).to_csv('/app/analysis/tables/pore_clearance_profiles.tsv',sep='\t',index=False)
