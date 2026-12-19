import json,collections,pathlib,re,requests
import numpy as np
from scipy.spatial.distance import cdist
from Bio.PDB import PDBParser,Polypeptide
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
D=pathlib.Path('proof/raw')
u=D/'sequence.txt'
if not u.exists(): u.write_text(requests.get('https://rest.uniprot.org/uniprotkb/P30613.fasta').text)
seq=''.join(u.read_text().splitlines()[1:])
print('R sequence length',len(seq))
r=json.loads((D/'clinvar.json').read_text())
subset={k:v for k,v in r.items() if any(t.get('trait_name')=='Deficiency of pyruvate kinase' for t in (v.get('germline_classification') or {}).get('trait_set',[]))}
print('all records',len(r),'deficiency trait records',len(subset))
tab=collections.Counter()
for v in subset.values():
 c=(v.get('germline_classification') or {}).get('description','missing')
 for m in v.get('molecular_consequence_list') or ['missing']:tab[m,c]+=1
for (m,c),n in sorted(tab.items(),key=lambda x:-x[1])[:25]:print(n,m,'|',c)
print('examples pathogenic truncating')
for k,v in [(k,v) for k,v in subset.items() if (v['germline_classification'] or {}).get('description')=='Pathogenic' and 'frameshift variant' in (v['molecular_consequence_list'] or [])][:4]:print(k,v['title'])
parser=PDBParser(QUIET=True)
align=PairwiseAligner(); align.mode='local'; align.match_score=2; align.mismatch_score=-1; align.open_gap_score=-5; align.extend_gap_score=-.5
def chainseq(chain):
 residues=[r for r in chain if r.id[0]==' ' and 'CA' in r]
 return residues,''.join(seq1(r.resname) for r in residues)
for pdb in ['14CK','8XFD','9WDO','9WDQ','9WDR','9WDT','2VGB','4IMA']:
 model=parser.get_structure(pdb,str(D/'pdb'/(pdb+'.pdb')))[0]
 lig=[a for c in model for r in c if r.resname=='WV2' for a in r if a.element!='H']
 print('\n',pdb,'ligand atoms',len(lig))
 for c in model:
  rs,cs=chainseq(c)
  if len(cs)<400:continue
  al=align.align(seq,cs)[0]
  mapping={}
  for (a,b),(x,y) in zip(*al.aligned):
   for i,j in zip(range(a,b),range(x,y)):mapping[j]=i+1
  print('chain',c.id,'length',len(cs),'mapped',len(mapping),'start',min(mapping.values()),'score',int(al.score))
  atoms=[a for r in rs for a in r if a.element!='H']
  if not lig:continue
  d=cdist([a.coord for a in atoms],[a.coord for a in lig])
  contacts={}
  index={r.id:r for r in rs}
  residmap={r.id:mapping.get(j) for j,r in enumerate(rs)}
  for i in np.where(d.min(axis=1)<4)[0]:
   a=atoms[i]; res=a.parent; pos=residmap.get(res.id)
   contacts[(pos,res.resname)]=round(min(contacts.get((pos,res.resname),99),float(d[i].min())),2)
  print('contacts <4A',sorted(contacts.items(),key=lambda z:z[0][0] or 0))
