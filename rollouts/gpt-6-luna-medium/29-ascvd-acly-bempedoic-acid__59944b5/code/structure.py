import requests
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors,AllChem,Descriptors
from Bio.PDB import MMCIFParser,NeighborSearch
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
D='/app/data/raw/'
j=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/W1K',timeout=40).json()
print('descriptors',j.get('pdbx_chem_comp_descriptor',[])[:1])
for k in j:
 if 'descriptor' in k: print(k,str(j[k])[:350])
ds=requests.get('https://files.rcsb.org/ligands/view/W1K.cif',timeout=40);print('cif',ds.status_code,len(ds.content));open(D+'W1K.cif','wb').write(ds.content)
w=MMCIF2Dict(D+'W1K.cif')
for k in w:
 if 'descriptor' in k: print(k,str(w[k])[:300])
sm=w['_pdbx_chem_comp_descriptor.descriptor']; ty=w['_pdbx_chem_comp_descriptor.type']
s=next(s for t,s in zip(ty,sm) if t=='SMILES_CANONICAL')
lig=Chem.MolFromSmiles(s);drug=Chem.SDMolSupplier(D+'drug.sdf')[0]
print('formulas',rdMolDescriptors.CalcMolFormula(drug),rdMolDescriptors.CalcMolFormula(lig))
rx=AllChem.ReactionFromSmarts('[C:1](=[O:2])[S:3]>>[C:1](=[O:2])O.[S:3]')
prod=rx.RunReactants((lig,))
for pair in prod:
 acid=pair[0];Chem.SanitizeMol(acid)
 print('hydrolysis acid matches drug',Chem.MolToSmiles(acid)==Chem.MolToSmiles(drug),rdMolDescriptors.CalcMolFormula(acid))
d=MMCIF2Dict(D+'9R90.cif')
for k in ['_exptl.method','_em_3d_reconstruction.resolution','_refine.ls_d_res_high','_entity_src_gen.pdbx_gene_src_scientific_name','_entity_poly.pdbx_strand_id']:
 print(k,d.get(k))
st=MMCIFParser(QUIET=True).get_structure('s',D+'9R90.cif')
model=next(st.get_models())
for chain in model:
 for res in chain:
  if res.resname=='W1K':
   atoms=[a for a in model.get_atoms() if a.parent.id[0]==' ' and a.element!='H']
   ns=NeighborSearch(atoms)
   contacts={}
   for a in res:
    if a.element=='H':continue
    for b in ns.search(a.coord,4):
     r=b.parent;key=(r.parent.id,r.resname,r.id[1]);dist=float(a-b)
     contacts[key]=min(contacts.get(key,99),dist)
   print('ligand',chain.id,res.id,'contacts <=4A',len(contacts),sorted([(k,round(v,2)) for k,v in contacts.items()],key=lambda x:x[1])[:30])
