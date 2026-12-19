import pandas as pd,numpy as np,itertools
from Bio.PDB import PDBParser
x=pd.read_excel('data/raw/GSE268606_Kantarci_RNAseq_FPKM.xlsx')
for gene in ['Scn9a','Trpv1','Ptger1','Ptger2','Ptger3','Ptger4']:
 v=x[x.iloc[:,0].astype(str).str.lower()==gene.lower()].iloc[0,1:].to_numpy(float)
 a=v[:3];b=v[7:];z=np.r_[a,b];obs=b.mean()-a.mean()
 dif=[]
 for inds in itertools.combinations(range(len(z)),len(a)):
  mask=np.zeros(len(z),bool);mask[list(inds)]=True
  dif.append(z[~mask].mean()-z[mask].mean())
 print(gene,'untreated',a,'PGE2',b,'difference',round(obs,3),'two-sided permutation',sum(abs(d)>=abs(obs)-1e-10 for d in dif), '/',len(dif))
for id in ['1EQG','4PH9']:
 m=PDBParser(QUIET=True).get_structure(id,'data/raw/'+id+'.pdb')[0]
 for c in m:
  lig=[r for r in c if r.resname=='IBP']
  if not lig: continue
  for a in lig[0]:
   if a.element=='O':
    ds=sorted((float(a-b),b.parent.resname,b.parent.id[1],b.name) for r in c if r.id[0]==' ' for b in r if b.element in ['N','O'])
    print(id,c.id,a.name,'nearest protein N/O',[(round(d,2),r,n,at) for d,r,n,at in ds[:2]])
