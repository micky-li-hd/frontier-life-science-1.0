from rdkit import Chem
from rdkit.Chem import AllChem,rdMolDescriptors
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import requests
w=MMCIF2Dict('/app/data/raw/W1K.cif')
s=next(s for t,s in zip(w['_pdbx_chem_comp_descriptor.type'],w['_pdbx_chem_comp_descriptor.descriptor']) if t=='SMILES_CANONICAL')
lig=Chem.MolFromSmiles(s)
drug=Chem.SDMolSupplier('/app/data/raw/drug.sdf')[0]
rx=AllChem.ReactionFromSmarts('[C:1](=[O:2])[S:3]>>[C:1](=[O:2])O.[S:3]')
coa=rx.RunReactants((lig,))[0][1]
Chem.SanitizeMol(coa)
print('CoA fragment',rdMolDescriptors.CalcMolFormula(coa))
join=AllChem.ReactionFromSmarts('[C:1](=[O:2])[O;H1:3].[S;H1:4]>>[C:1](=[O:2])[S:4]')
out=join.RunReactants((drug,coa))
seen=set()
for p in out:
 m=p[0];Chem.SanitizeMol(m);sm=Chem.MolToSmiles(m)
 if sm in seen:continue
 seen.add(sm)
 print('predicted thioester',rdMolDescriptors.CalcMolFormula(m),Chem.MolToInchiKey(m),sm,flush=True)
 q={'query':{'type':'terminal','service':'chemical','parameters':{'value':{'type':'descriptor','value':sm,'format':'smiles'},'match_type':'graph-exact'}},'return_type':'mol_definition'}
 try:
  r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60);print('chemical search',r.status_code,r.text[:1500],flush=True)
 except Exception as e:print(e)
