import requests
from Bio.PDB import PDBParser,NeighborSearch
from Bio.SeqUtils import seq1
u='https://files.rcsb.org/download/6NZP.pdb'
r=requests.get(u);r.raise_for_status();open('/app/data/raw/6NZP.pdb','wb').write(r.content)
m=PDBParser(QUIET=True).get_structure('x','/app/data/raw/6NZP.pdb')[0]
for c in m:
 lig=[a for res in c if res.resname=='LB7' for a in res if a.element!='H']
 if not lig: continue
 prot=[a for res in c if res.id[0]==' ' for a in res if a.element!='H']
 ns=NeighborSearch(prot)
 print('chain',c.id,'ligand atoms',len(lig),'protein atoms',len(prot))
 contacts={}
 polar=[]
 for a in lig:
  for b in ns.search(a.coord,4.0):
   res=b.get_parent(); key=(res.resname,res.id[1]);d=a-b
   contacts[key]=min(contacts.get(key,99),d)
   if a.element in 'NO' and b.element in 'NO' and d<=3.5: polar.append((a.name,res.resname,res.id[1],b.name,round(d,2)))
 print('residues <=4A',sorted((k,round(v,2)) for k,v in contacts.items()))
 print('N/O pairs <=3.5A',polar)
