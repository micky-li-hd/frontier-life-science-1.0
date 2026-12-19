from Bio.PDB import PDBParser,Superimposer
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
from scipy.spatial.distance import cdist
import numpy as np,json,csv,re,glob
from pathlib import Path
p=Path('data/raw')
def load(i):return PDBParser(QUIET=True).get_structure(i,str(p/(i+'.pdb')))[0]
def protein(c):return {r.id[1]:r for r in c if r.id[0]==' ' and 'CA' in r}
def contacts(model,chain,lig):
 c=model[chain]; ls=[r for r in c if r.resname==lig]
 out=[]
 for l in ls:
  la=[a for a in l if a.element!='H']
  for n,r in protein(c).items():
   ra=[a for a in r if a.element!='H']
   d=cdist([a.coord for a in la],[a.coord for a in ra])
   for x,y in zip(*np.where(d<=4.0)):
    a,b=la[x],ra[y]
    out.append((n,r.resname,a.name,b.name,round(float(d[x,y]),2),a.element in 'NO' and b.element in 'NO'))
 return out
for i,lig in [('3S5Y','DGJ'),('4DO5','DGJ')]:
 m=load(i); print('\nCONTACTS',i)
 for chain in ['A','B']:
  if chain not in m:continue
  out=contacts(m,chain,lig); print(chain,'pairs',len(out),'residues',sorted(set((x[0],x[1]) for x in out)))
  print('NO pairs <=3.5', [x for x in out if x[4]<=3.5 and x[5]])
 with open('analysis/tables/'+i+'_contacts.csv','w') as f:
  w=csv.writer(f);w.writerow(['resnum','resname','lig_atom','protein_atom','distance_A','NO_pair']);w.writerows(contacts(m,'A',lig))
apo=load('1R46');bound=load('3S5Y')
a=protein(apo['A']); b=protein(bound['A'])
common=sorted(n for n in a.keys() & b.keys() if n<=429 and a[n].resname==b[n].resname)
sup=Superimposer();sup.set_atoms([a[n]['CA'] for n in common],[b[n]['CA'] for n in common])
rot,tran=sup.rotran
disp={n:float(np.linalg.norm(b[n]['CA'].coord@rot+tran-a[n]['CA'].coord)) for n in common}
print('\nCA fit',len(common),'RMSD',sup.rms)
print('largest CA displacements',sorted(disp.items(),key=lambda x:-x[1])[:15])
print('pocket CA displacement',[(n,round(disp[n],2)) for n in sorted(set(x[0] for x in contacts(bound,'A','DGJ'))) if n in disp])
# Align NAGA and GLA by sequence, then fit matched CA and compare homologous positions
naga=protein(load('4DO5')['A'])
sa=''.join(seq1(r.resname) for r in b.values()); sn=''.join(seq1(r.resname) for r in naga.values())
al=PairwiseAligner();al.mode='global';al.match_score=2;al.mismatch_score=-1;al.open_gap_score=-8;al.extend_gap_score=-0.5
alignment=al.align(sa,sn)[0]; ix=alignment.indices
bn=list(b); nn=list(naga)
pairs=[(bn[x],nn[y]) for x,y in zip(*ix) if x>=0 and y>=0]
su=Superimposer();su.set_atoms([b[x]['CA'] for x,y in pairs],[naga[y]['CA'] for x,y in pairs])
mapping=dict(pairs)
print('GLA NAGA aligned',len(pairs),'CA RMSD',su.rms)
pocket=sorted(set(x[0] for x in contacts(bound,'A','DGJ')))
print('pocket homologs',[(x,b[x].resname,mapping.get(x),naga[mapping[x]].resname if x in mapping else '-') for x in pocket])
print('NAGA DGJ contacts',contacts(load('4DO5'),'A','DGJ')[:30])
# map ClinVar protein substitutions, require GLA gene and matching canonical reference
seq=json.loads((p/'gla.json').read_text())['sequence']['value']
rows=[]; skipped=0
for f in sorted(p.glob('clin_*.json')):
 j=json.loads(f.read_text()).get('result',{})
 for k in j.get('uids',[]):
  v=j[k]; title=v['title']
  if '(GLA)' not in title:continue
  m=re.search(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=)',title)
  if not m:continue
  ref,num,alt=m.groups();num=int(num)
  if not 1<=num<=len(seq) or seq1(ref)!=seq[num-1]:skipped+=1;continue
  if alt=='=' or alt==ref or alt=='Ter':continue
  cl=v['germline_classification']; traits='|'.join(t['trait_name'] for t in cl['trait_set'])
  if 'Fabry' not in traits:continue
  rows.append((v['accession'],num,ref,alt,cl['description'],cl['review_status'],num in a,num in pocket))
with open('analysis/tables/variants.csv','w') as f:
 w=csv.writer(f);w.writerow(['accession','position','ref','alt','classification','review','apo_present','pocket']);w.writerows(rows)
from collections import Counter
print('variant reference mismatches',skipped,'mapped Fabry missense',len(rows))
print('classes',Counter(r[4] for r in rows))
for cl in ['Pathogenic','Likely pathogenic','Benign','Likely benign','Uncertain significance']:
 rr=[r for r in rows if r[4]==cl]; print(cl,len(rr),'structure',sum(r[6] for r in rr),'pocket',sum(r[7] for r in rr),'examples',rr[:4])
