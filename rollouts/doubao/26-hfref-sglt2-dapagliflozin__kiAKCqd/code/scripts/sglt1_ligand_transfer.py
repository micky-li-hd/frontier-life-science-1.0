import gemmi,numpy as np,pandas as pd,json
from collections import defaultdict
m=pd.read_csv('/app/analysis/tables/sglt2_to_sglt1_alignment_map.tsv',sep='\t')
map2to1={int(r.sglt2_resnum):int(r.sglt1_resnum) for r in m.itertuples() if pd.notna(r.sglt1_resnum)}
map1to2={v:k for k,v in map2to1.items()}
j=json.load(open('/app/data/raw/uniprot/P31639.json'))
tm=[(f['location']['start']['value'],f['location']['end']['value']) for f in j['features'] if f['type']=='Transmembrane']
def istm(i): return any(a<=i<=b for a,b in tm)
def chain_and_ca(pdb):
 st=gemmi.read_structure(f'/app/data/raw/rcsb/{pdb}.cif'); model=st[0]
 ch=max(model,key=lambda c:sum(1 for r in c if gemmi.find_tabulated_residue(r.name).is_amino_acid()))
 ca={}
 for r in ch:
  if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
  i=r.seqid.num
  if pdb=='7WMV': i=map1to2.get(i)
  if i is None: continue
  a=r.find_atom('CA','*')
  if a and i not in ca: ca[i]=np.array([a.pos.x,a.pos.y,a.pos.z])
 return st,ch,ca
st2,ch2,ca2=chain_and_ca('8HEZ'); st1,ch1,ca1=chain_and_ca('7WMV')
ids=[i for i in set(ca2)&set(ca1) if istm(i)]
P=np.array([ca2[i] for i in ids]); Q=np.array([ca1[i] for i in ids]); Pm=P.mean(0); Qm=Q.mean(0)
U,S,Vt=np.linalg.svd((P-Pm).T@(Q-Qm)); d=np.sign(np.linalg.det(Vt.T@U.T)); R=Vt.T@np.diag([1,1,d])@U.T
print('TM fit n',len(ids),'rmsd',np.sqrt(np.mean(np.sum(((P-Pm)@R.T+Qm-Q)**2,axis=1))))
ligres=next(r for r in ch2 if r.name=='LE6')
L=np.array([[a.pos.x,a.pos.y,a.pos.z] for a in ligres]); Lfit=(L-Pm)@R.T+Qm
# ligand atom names in same order
lnames=[a.name for a in ligres]
# SGLT1 protein atoms and min distance per residue
rows=[]
for r in ch1:
 if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
 i1=r.seqid.num; i2=map1to2.get(i1)
 pairs=[]
 for a in r:
  if a.element.name=='H': continue
  X=np.array([a.pos.x,a.pos.y,a.pos.z])
  ds=np.linalg.norm(Lfit-X,axis=1)
  k=int(np.argmin(ds)); pairs.append((float(ds[k]),a.name,lnames[k]))
 if pairs and min(x[0] for x in pairs)<=5.0:
  pairs.sort(); mn=pairs[0]
  rows.append({'sglt1_resnum':i1,'sglt1_aa':r.name,'sglt2_resnum':i2,'min_dist_transferred_A':mn[0],
   'protein_atom':mn[1],'ligand_atom':mn[2],'n_pairs_le5':sum(x[0]<=5 for x in pairs),
   'n_pairs_lt2.5':sum(x[0]<2.5 for x in pairs),'n_pairs_lt3.0':sum(x[0]<3 for x in pairs)})
df=pd.DataFrame(rows).sort_values('min_dist_transferred_A')
df.to_csv('/app/analysis/tables/sglt1_7WMV_transferred_dapagliflozin_contacts.tsv',sep='\t',index=False)
print(df.to_string(index=False))
print('residues with any pair <2.5A',df[df["n_pairs_lt2.5"]>0][['sglt1_resnum','sglt1_aa','min_dist_transferred_A']].to_dict('records'))
