from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial import cKDTree
from collections import defaultdict
import numpy as np, pandas as pd, json, os

AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def residues(chain):
 return [r for r in chain if is_aa(r,standard=True)]

def heavy_atoms(res):
 return [a for a in res.get_atoms() if a.element!='H']

def analyze(pdb,ag,abs):
 model=PDBParser(QUIET=True).get_structure(pdb,f'data/raw/rcsb/{pdb}.pdb')[0]
 agr=residues(model[ag]); abrs=[r for c in abs for r in residues(model[c])]
 abatoms=[(a,r) for r in abrs for a in heavy_atoms(r)]
 coords=np.array([a.coord for a,r in abatoms])
 tree=cKDTree(coords)
 pairs=defaultdict(lambda:{'min':999,'n_atom_pairs':0,'contacts':[]})
 for ar in agr:
  for a in heavy_atoms(ar):
   inds=tree.query_ball_point(a.coord,5.0)
   for i in inds:
    aa,br=abatoms[i]
    d=float(np.linalg.norm(a.coord-aa.coord))
    key=(ar.id[1],ar.id[2].strip(),AA3[ar.resname],br.parent.id,br.id[1],br.id[2].strip(),AA3[br.resname])
    p=pairs[key]; p['min']=min(p['min'],d); p['n_atom_pairs']+=1
    if d<=4.0: p['contacts'].append((a.name,aa.name,round(d,3)))
 rows=[]
 for (arnum,aic,aa,bc,brnum,bic,ba),v in pairs.items():
  rows.append(dict(pdb=pdb,antigen_chain=ag,antibody_chains='+'.join(abs),antigen_res=arnum,antigen_icode=aic,antigen_aa=aa,
   antibody_chain=bc,antibody_res=brnum,antibody_icode=bic,antibody_aa=ba,min_distance=round(v['min'],3),atom_pairs_5A=v['n_atom_pairs'],
   polar_contacts=sum(1 for x in v['contacts'] if x[0][0] in 'NO' and x[1][0] in 'NO' and x[2]<=3.5)))
 df=pd.DataFrame(rows).sort_values(['antigen_res','antibody_chain','antibody_res'])
 return model,agr,abrs,df

allc=[]; summary=[]
for pdb,complexes in [('4OGX',[('A',['H','L'])]),('4OGY',[('A',['H','L']),('B',['M','N'])])]:
 for ag,abs in complexes:
  model,agr,abrs,df=analyze(pdb,ag,abs)
  tag=f'{pdb}_{ag}_'+''.join(abs)
  df.to_csv(f'analysis/tables/interface_residue_pairs_{tag}.tsv',sep='\t',index=False)
  allc.append(df)
  for cutoff in [4.0,4.5,5.0]:
   sub=df[df.min_distance<=cutoff]
   epi=sorted(sub.antigen_res.unique()); para=sub[['antibody_chain','antibody_res','antibody_aa']].drop_duplicates()
   summary.append(dict(complex=tag,cutoff=cutoff,epitope_n=len(epi),paratope_n=len(para),
    heavy_contacts=len(sub),antigen_residues=';'.join(map(str,epi)),
    heavy_paratope=';'.join(f'{c}:{r}{a}' for c,r,a in para[['antibody_chain','antibody_res','antibody_aa']].itertuples(index=False)),
    light_paratope=';'.join(f'{c}:{r}{a}' for c,r,a in para[para.antibody_chain.isin(['L','N'])][['antibody_chain','antibody_res','antibody_aa']].itertuples(index=False))))
  print('\n###',tag)
  sub=df[df.min_distance<=4.5]
  epi=sub.groupby(['antigen_res','antigen_aa']).agg(min_d=('min_distance','min'),n_pairs=('atom_pairs_5A','sum'),polar=('polar_contacts','sum')).reset_index()
  print('EPITOPE <=4.5A',len(epi))
  print(epi.to_string(index=False))
  para=sub.groupby(['antibody_chain','antibody_res','antibody_aa']).agg(min_d=('min_distance','min'),n_pairs=('atom_pairs_5A','sum')).reset_index()
  print('PARATOPE <=4.5A',len(para))
  print(para.to_string(index=False))
  # catalytic and selected substrate pocket positions
  print('Catalytic/selected antigen residues: min antibody distance')
  for pos in [434,483,578,572,599,609,433,576,577,579]:
   r=[r for r in agr if r.id[1]==pos]
   if not r: print(pos,'missing'); continue
   r=r[0]
   ds=[]
   for ar in abrs:
    for a in heavy_atoms(r):
     for b in heavy_atoms(ar):
      ds.append((np.linalg.norm(a.coord-b.coord),ar.parent.id,ar.id[1],ar.resname,a.name,b.name))
   d,bc,br,bn,an,bn2=min(ds)
   print(pos,AA3[r.resname],r.id[2].strip(),round(d,2),f'{bc}:{br}{bn}',an,bn2)
allc=pd.concat(allc,ignore_index=True)
allc.to_csv('analysis/tables/interface_all_pairs.tsv',sep='\t',index=False)
pd.DataFrame(summary).to_csv('analysis/tables/interface_summary.tsv',sep='\t',index=False)
print('\nSUMMARY')
print(pd.DataFrame(summary)[['complex','cutoff','epitope_n','paratope_n','heavy_contacts']].to_string(index=False))
