from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.SASA import ShrakeRupley
import pandas as pd, numpy as np, os

AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def clean(model,keep):
 for c in list(model):
  if c.id not in keep: model.detach_child(c.id)
 for c in model:
  for r in list(c):
   if not is_aa(r,standard=True): c.detach_child(r.id)

def res_sasa(pdb,ag,abs):
 # complex
 m=PDBParser(QUIET=True).get_structure('x',f'data/raw/rcsb/{pdb}.pdb')[0]
 clean(m,{ag,*abs})
 ShrakeRupley(n_points=200).compute(m,level='R')
 comp={(c.id,r.id[1]):r.sasa for c in m for r in c}
 # antigen free
 m2=PDBParser(QUIET=True).get_structure('x',f'data/raw/rcsb/{pdb}.pdb')[0]
 clean(m2,{ag})
 ShrakeRupley(n_points=200).compute(m2,level='R')
 free_ag={r.id[1]:r.sasa for r in m2[ag]}
 # antibody free
 m3=PDBParser(QUIET=True).get_structure('x',f'data/raw/rcsb/{pdb}.pdb')[0]
 clean(m3,set(abs))
 ShrakeRupley(n_points=200).compute(m3,level='R')
 free_ab={(c.id,r.id[1]):r.sasa for c in m3 for r in c}
 ag_bsa=sum(free_ag[i]-comp[(ag,i)] for i in free_ag)
 ab_bsa=sum(free_ab[k]-comp[k] for k in free_ab)
 return ag_bsa,ab_bsa,free_ag,comp,free_ab

rows=[]
for pdb,ag,abs in [('4OGX','A',['H','L']),('4OGY','A',['H','L']),('4OGY','B',['M','N'])]:
 agb,abb,freeag,comp,freeab=res_sasa(pdb,ag,abs)
 tag=f'{pdb}_{ag}_'+''.join(abs)
 rows.append(dict(complex=tag,antigen_BSA_A2=round(agb,1),antibody_BSA_A2=round(abb,1),mean_interface_A2=round((agb+abb)/2,1)))
 print(tag,'antigen BSA',round(agb,1),'antibody BSA',round(abb,1),'mean',round((agb+abb)/2,1))
 # per antigen burial
 pd.DataFrame([dict(antigen_res=i,free_SASA=round(v,2),complex_SASA=round(comp[(ag,i)],2),buried=round(v-comp[(ag,i)],2)) for i,v in freeag.items()]).to_csv(f'analysis/tables/sasa_{tag}_antigen.tsv',sep='\t',index=False)
pd.DataFrame(rows).to_csv('analysis/tables/interface_sasa.tsv',sep='\t',index=False)

# consensus at <=4.5 A among all three and A/H-L copies
dfs=[]
for fn in os.listdir('analysis/tables'):
 if fn.startswith('interface_residue_pairs_'):
  d=pd.read_csv('analysis/tables/'+fn,sep='\t'); dfs.append(d)
df=pd.concat(dfs)
core=df[df.min_distance<=4.5]
sets={tag:set(g.antigen_res) for tag,g in core.groupby('antigen_chain')}
# use complex labels from pdb and chains
labels=sorted(core.apply(lambda r:f"{r.pdb}_{r.antigen_chain}",axis=1).unique())
print('labels',labels)
bylabel={lab:set(g.antigen_res) for lab,g in core.groupby(core.pdb+'_'+core.antigen_chain)}
all3=set.intersection(*bylabel.values())
print('epitope consensus all 3',len(all3),sorted(all3))
print('union',len(set.union(*bylabel.values())),sorted(set.union(*bylabel.values())))
# key distances summary across copies
keys=[434,483,572,578,599,609]
out=[]
for p in keys:
 row={'uniprot_res':p}
 for lab,g in core.groupby(core.pdb+'_'+core.antigen_chain):
  x=g[g.antigen_res==p]
  row[lab+'_min']=round(x.min_distance.min(),2) if len(x) else None
 out.append(row)
print(pd.DataFrame(out).to_string(index=False))
pd.DataFrame(out).to_csv('analysis/tables/catalytic_residue_distances.tsv',sep='\t',index=False)
