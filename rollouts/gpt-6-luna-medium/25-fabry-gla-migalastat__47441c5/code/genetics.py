import json,glob,re,csv
from pathlib import Path
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
from scipy.stats import fisher_exact,mannwhitneyu
import numpy as np
p=Path('data/raw');seq=json.loads((p/'gla.json').read_text())['sequence']['value']
c=PDBParser(QUIET=True).get_structure('b',str(p/'3S5Y.pdb'))[0]['A']
lig=[r for r in c if r.resname=='DGJ'][0]
lc=np.array([a.coord for a in lig if a.element!='H'])
d={r.id[1]:float(cdist([a.coord for a in r if a.element!='H'],lc).min()) for r in c if r.id[0]==' ' and 'CA' in r}
rows=[];seen=set()
for f in sorted(p.glob('clin_*.json')):
 j=json.loads(f.read_text()).get('result',{})
 for k in j.get('uids',[]):
  v=j[k];title=v['title'];cl=v['germline_classification']
  if '(GLA)' not in title or k in seen:continue
  seen.add(k)
  m=re.search(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=)',title)
  if not m:continue
  ref,n,alt=m.groups();n=int(n)
  if not 1<=n<=len(seq) or seq[n-1]!=seq1(ref) or alt in [ref,'=','Ter']:continue
  rows.append((v['accession'],n,ref,alt,cl['description'],d.get(n), '|'.join(t['trait_name'] for t in cl['trait_set'])))
with open('analysis/tables/all_variants.csv','w') as f:
 w=csv.writer(f);w.writerow(['accession','position','ref','alt','class','min_lig_A','traits']);w.writerows(rows)
path=[r for r in rows if r[4] in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'] and r[5] is not None]
ben=[r for r in rows if r[4] in ['Benign','Likely benign','Benign/Likely benign'] and r[5] is not None]
vus=[r for r in rows if r[4]=='Uncertain significance' and r[5] is not None]
for name,rr in [('P/LP',path),('B/LB',ben),('VUS',vus)]:
 print(name,'n',len(rr),'unique sites',len(set(r[1] for r in rr)),'within 4A',sum(r[5]<=4 for r in rr),'median distance',np.median([r[5] for r in rr]) if rr else None)
 print('pocket examples',[(r[:5],round(r[5],2)) for r in rr if r[5]<=4][:12])
 print('nonpocket examples',[(r[:5],round(r[5],2)) for r in rr if r[5]>15][:4])
a=sum(r[5]<=4 for r in path);b=sum(r[5]<=4 for r in ben)
print('Fisher P vs benign',fisher_exact([[a,len(path)-a],[b,len(ben)-b]]))
print('Fisher P vs VUS',fisher_exact([[a,len(path)-a],[sum(r[5]<=4 for r in vus),sum(r[5]>4 for r in vus)]]))
