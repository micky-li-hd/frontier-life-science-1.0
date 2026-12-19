import requests
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from Bio.PDB import PDBParser,Polypeptide
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
u='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/4594/SDF'
r=requests.get(u,timeout=40);r.raise_for_status()
open('/app/analysis/omeprazole.sdf','wb').write(r.content)
m=Chem.SDMolSupplier('/app/analysis/omeprazole.sdf')[0]
print('formula',rdMolDescriptors.CalcMolFormula(m),'MW',Descriptors.MolWt(m),'isomeric smiles',Chem.MolToSmiles(m))
for a in m.GetAtoms():
 if a.GetSymbol() in ['S','N']:
  print('atom',a.GetIdx(),a.GetSymbol(),'neighbors',[(b.GetSymbol(),str(m.GetBondBetweenAtoms(a.GetIdx(),b.GetIdx()).GetBondType())) for b in a.GetNeighbors()])
p=PDBParser(QUIET=True).get_structure('6JXK','/app/analysis/6JXK.pdb')[0]
chain=p['A']
ion=next(a for a in chain.get_atoms() if a.get_parent().id[1]==1106 and a.element=='K')
cys=sorted((float(r['SG']-ion),r.id[1]) for r in chain if r.resname=='CYS' and 'SG' in r)
print('nearest cysteine SG to chain A ion 1106',[(round(d,2),n) for d,n in cys[:10]])
j=requests.get('https://rest.uniprot.org/uniprotkb/P20648.json',timeout=30).json()
human=j['sequence']['value']
res=[r for r in chain if r.id[0]==' ' and 'CA' in r]
pig=''.join(seq1(r.resname,custom_map={'UNK':'X'}) for r in res)
align=PairwiseAligner(mode='local',match_score=2,mismatch_score=-1,open_gap_score=-8,extend_gap_score=-0.5).align(human,pig)[0]
pairs=align.indices
valid=[(i,k) for i,k in zip(*pairs) if i>=0 and k>=0]
print('human/pig chain aligned',len(valid),'identical',sum(human[i]==pig[k] for i,k in valid))
mapping={res[k].id[1]:i+1 for i,k in valid}
for d,n in cys[:5]:
 h=mapping.get(n); print('pig cysteine',n,'human position',h,'human residue',human[h-1] if h else None,'distance',round(d,2))
for n in [338,339,341,343,795,820]:
 h=mapping.get(n)
 print('site residue pig',n,'human',h,human[h-1] if h else None)
