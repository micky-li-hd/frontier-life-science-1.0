import gemmi,numpy as np,pandas as pd,json,os
from Bio import SeqIO, Align
# mapping from previous script
m=pd.read_csv('/app/analysis/tables/sglt2_to_sglt1_alignment_map.tsv',sep='\t')
map1to2={int(r.sglt1_resnum):int(r.sglt2_resnum) for r in m.itertuples() if pd.notna(r.sglt1_resnum)}
# TM segments hSGLT2 from UniProt JSON
j=json.load(open('/app/data/raw/uniprot/P31639.json'))
tm=[]
for f in j['features']:
 if f['type']=='Transmembrane': tm.append((f['location']['start']['value'],f['location']['end']['value']))
def tmnum(i):
 for k,(a,b) in enumerate(tm):
  if a<=i<=b: return k
 return None

def coords(pdb):
 st=gemmi.read_structure(f'/app/data/raw/rcsb/{pdb}.cif'); model=st[0]
 out={}
 # choose protein chain with most amino acids
 chains=[]
 for ch in model:
  n=sum(1 for r in ch if gemmi.find_tabulated_residue(r.name).is_amino_acid())
  chains.append((n,ch))
 n,ch=max(chains,key=lambda x:x[0])
 for r in ch:
  if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
  ca=r.find_atom('CA','*')
  if not ca: continue
  i=r.seqid.num
  if pdb in ['7WMV','7YNI','7SL8','7SLA']:
   i=map1to2.get(i)
   if i is None: continue
  # only canonical range; duplicates possible in multimers but selected chain
  if i not in out: out[i]=np.array([ca.pos.x,ca.pos.y,ca.pos.z])
 return out

def rmsd_fit(P,Q):
 Pc=P-P.mean(0); Qc=Q-Q.mean(0)
 U,S,Vt=np.linalg.svd(Pc.T@Qc)
 d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d]); R=Vt.T@D@U.T
 Prot=Pc@R.T
 return np.sqrt(np.mean(np.sum((Prot-Qc)**2,axis=1))),R,Prot

pdbs=['8HEZ','7VSI','8HDH','8HG7','8HB0','7YNJ','7YNK','9KKQ','9KKW','9KMN','7WMV','7YNI','7SL8','7SLA']
C={p:coords(p) for p in pdbs}
print('residue counts', {p:len(c) for p,c in C.items()})
rows=[]
ref='8HEZ'
for p in pdbs:
 common=sorted(set(C[ref])&set(C[p]))
 for subset in ['all','TM']:
  ids=[i for i in common if subset=='all' or tmnum(i) is not None]
  P=np.array([C[ref][i] for i in ids]); Q=np.array([C[p][i] for i in ids])
  r,R,Prot=rmsd_fit(P,Q)
  rows.append({'ref':ref,'other':p,'subset':subset,'n_ca':len(ids),'rmsd_A':r})
  if subset=='TM':
   # per-TM helix RMSD after global TM fit
   per=[]
   for k,(a,b) in enumerate(tm):
    ii=[i for i in ids if a<=i<=b]
    if len(ii)>=4:
     Pp=np.array([C[ref][i] for i in ii]); QQ=np.array([C[p][i] for i in ii])
     # apply global ref->other rotation to this helix
     Ppfit=(Pp-P.mean(0))@R.T + Q.mean(0)
     per.append((k,np.sqrt(np.mean(np.sum((Ppfit-QQ)**2,axis=1))),np.mean(QQ-Ppfit,axis=0)))
   if p in ['7YNJ','7YNK','7VSI','7WMV']:
    print('\nPER-TM displacement',p)
    for k,rk,v in per: print(k,tm[k],f'rmsd={rk:.2f}',f'vec={v[0]:.1f},{v[1]:.1f},{v[2]:.1f}')
df=pd.DataFrame(rows); df.to_csv('/app/analysis/tables/structure_ca_rmsd_vs_8HEZ.tsv',sep='\t',index=False)
print('\nRMSD table')
print(df.pivot(index='other',columns='subset',values='rmsd_A').to_string())
