import pandas as pd,numpy as np,gzip,csv
from Bio.PDB import PDBParser,NeighborSearch
from scipy import stats
from pathlib import Path
p=Path('data/raw')
for id in ['1EQG','4PH9']:
 m=PDBParser(QUIET=True).get_structure(id,p/(id+'.pdb'))[0]
 for chain in m:
  lig=[r for r in chain if r.resname=='IBP']
  if not lig: continue
  atoms=[a for r in chain if r.id[0]==' ' for a in r if a.element!='H']
  ns=NeighborSearch(atoms)
  hits={}
  for a in lig[0]:
   if a.element=='H': continue
   for b in ns.search(a.coord,4.0):
    r=b.parent; key=f'{r.resname}{r.id[1]}'
    d=float(a-b)
    hits[key]=min(hits.get(key,999),d)
  print(id,chain.id,'contacts <=4A',sorted((k,round(v,2)) for k,v in hits.items()))
x=pd.read_excel(p/'GSE268606_Kantarci_RNAseq_FPKM.xlsx')
print('DRG rows',len(x),'unique names',x.iloc[:,0].nunique())
for gene in ['Ptgs1','Ptgs2','Ptges','Ptger1','Ptger2','Ptger3','Ptger4','Scn9a','Trpv1']:
 rows=x[x.iloc[:,0].astype(str).str.lower()==gene.lower()].iloc[:,1:]
 print(gene,'rows',len(rows))
 if len(rows)==1:
  v=rows.iloc[0].to_numpy(float)
  print('means untreated SCCM PGE2',*[round(float(np.mean(z)),3) for z in [v[:3],v[3:7],v[7:]]])
  print('log2 ratio PGE2 vs untreated +0.1',round(float(np.log2((v[7:].mean()+.1)/(v[:3].mean()+.1))),3))
x=pd.read_csv(p/'GSE253438_counts_per_sample_acute_trap_brain_031723.csv.gz')
s=gzip.open(p/'GSE253438_series_matrix.txt.gz','rt').read().splitlines()
def field(prefix):
 line=next(l for l in s if l.startswith(prefix))
 return next(csv.reader([line],delimiter='\t'))[1:]
titles=field('!Sample_title')
chars=[next(csv.reader([l],delimiter='\t'))[1:] for l in s if l.startswith('!Sample_characteristics_ch1')]
print('metadata fields',[(a[0],len(a)) for a in chars])
meta={t:dict(zip(['tissue','cell','genotype','treatment'],[a[i] for a in chars[:4]])) for i,t in enumerate(titles)}
cols=list(x.columns[4:])
sel=[]
for c in cols:
 t=c.replace('X','',1).replace('.BAM','').replace('.','-')
 if t in meta and meta[t]['cell']=='cell type: endothelium' and meta[t]['genotype']=='genotype: wt':
  sel.append((c,meta[t]['treatment']))
print('selected',sel)
if sel:
 cs=[a for a,b in sel]; totals=x[cs].sum()
 for gene in ['Ptgs1','Ptgs2','Ptges','Il6ra','Socs3']:
  z=x[x.SYMBOL.str.lower()==gene.lower()]
  if len(z)!=1: print(gene,'rows',len(z));continue
  v=(z[cs].iloc[0]/totals*1e6)
  a=np.array([v[c] for c,t in sel if t=='treatment: saline'])
  b=np.array([v[c] for c,t in sel if t=='treatment: LPS'])
  print(gene,'saline CPM',a.round(2),'LPS CPM',b.round(2))
  if len(a)>1 and len(b)>1: print('mean ratio',round((b.mean()+.1)/(a.mean()+.1),3),'Welch log p',stats.ttest_ind(np.log2(a+.1),np.log2(b+.1),equal_var=False).pvalue)
