import pandas as pd,numpy as np,gzip,requests,os
from rdkit import Chem
from rdkit.Chem import Descriptors,rdMolDescriptors
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
D='/app/data/raw/'
g=pd.read_csv(D+'gtex.gct.gz',sep='\t',skiprows=2)
for gene in ['ACLY','SLC27A2','ACSS2','HMGCR','LDLR']:
 x=g[g.Description==gene].iloc[0,2:].astype(float).sort_values(ascending=False)
 print('EXPR',gene,'median',round(x.median(),3),'top',x.head(6).round(2).to_dict(),'selected',x.reindex(['Liver','Artery - Coronary','Artery - Aorta','Muscle - Skeletal','Whole Blood']).round(2).to_dict())
l=pd.read_csv('/app/analysis/ldl.tsv',sep='\t',header=None,names='rs chr pos ref alt n studies af logp p lnbf logpgc pgc beta se pm'.split(),skipinitialspace=True)
c=pd.read_csv('/app/analysis/cad.tsv',sep='\t',header=None,names='chr pos ref alt rsids nearest_genes pval mlogp beta sebeta af_alt af_alt_cases af_alt_controls'.split())
for label,d,p,cols in [('LDL',l,'pm',['rs','pos','ref','alt','af','beta','se','pm']),('CAD',c,'pval',['rsids','pos','ref','alt','af_alt','beta','sebeta','pval'])]:
 print(label,'n',len(d),'min',d[p].min(),'p<5e-8',sum(d[p]<5e-8));print(d.nsmallest(5,p)[cols].to_string(index=False))
m=l.merge(c,left_on='rs',right_on='rsids')
print('rs matches',len(m)); print(m.nsmallest(5,'pm')[['rs','ref_x','alt_x','beta_x','pm','ref_y','alt_y','beta_y','pval']].to_string(index=False))
for url,name in [('https://files.rcsb.org/download/9R90.cif','9R90.cif'),('https://files.rcsb.org/ligands/download/W1K.sdf','W1K.sdf')]:
 if not os.path.exists(D+name):
  r=requests.get(url,timeout=90);print(name,r.status_code,len(r.content));r.raise_for_status();open(D+name,'wb').write(r.content)
drug=Chem.SDMolSupplier(D+'drug.sdf')[0]; lig=Chem.SDMolSupplier(D+'W1K.sdf')[0]
for name,mol in [('drug',drug),('W1K',lig)]:
 print('CHEM',name,rdMolDescriptors.CalcMolFormula(mol),round(Descriptors.MolWt(mol),3),Chem.MolToSmiles(mol)[:300])
d=MMCIF2Dict(D+'9R90.cif')
for k in ['_exptl.method','_em_3d_reconstruction.resolution','_refine.ls_d_res_high','_entity_poly.pdbx_seq_one_letter_code_can']:
 print(k,str(d.get(k,[]))[:130])
