import numpy as np,json
from rdkit import Chem
from rdkit.Chem import AllChem,AllChem as AC,rdMolAlign
from meeko import MoleculePreparation,PDBQTWriterLegacy,PDBQTMolecule,RDKitMolCreate
from vina import Vina
template=Chem.SDMolSupplier('LKB.sdf',removeHs=True)[0]
p=Chem.MolFromPDBFile('native.pdb',removeHs=True)
native=AC.AssignBondOrdersFromTemplate(template,p)
xyz=np.array(native.GetConformer().GetPositions())
center=xyz.mean(axis=0)
print('native center',center,flush=True)
# closest deleted receptor residues to the ligand
bad=[37,70,118,130,143,273,275,278,279,281,284,300,318,332,335]
for n in bad:
 lines=[l for l in open('receptor.pdb') if l.startswith('ATOM') and int(l[22:26])==n]
 if lines:
  pos=np.array([[float(l[k:k+8]) for k in (30,38,46)] for l in lines])
  print('deleted residue',n,'nearest ligand',round(np.linalg.norm(pos[:,None,:]-xyz[None,:,:],axis=2).min(),2))
def prep(m,path):
 setup=MoleculePreparation().prepare(m)[0]
 s,ok,err=PDBQTWriterLegacy.write_string(setup)
 assert ok,err
 open(path,'w').write(s)
nativeH=Chem.AddHs(native,addCoords=True)
prep(nativeH,'crystal.pdbqt')
drugsm=json.load(open('drug.json'))['PropertyTable']['Properties'][0]['SMILES']
for name,mol in [('native',Chem.MolFromSmiles(Chem.MolToSmiles(native))),('drug',Chem.MolFromSmiles(drugsm))]:
 mol=Chem.AddHs(mol)
 code=AllChem.EmbedMolecule(mol,randomSeed=42)
 assert code==0
 AllChem.MMFFOptimizeMolecule(mol)
 prep(mol,name+'.pdbqt')
v=Vina(sf_name='vina',cpu=2,seed=42,verbosity=0)
v.set_receptor('receptor.pdbqt')
v.compute_vina_maps(center=center.tolist(),box_size=[22,22,22])
v.set_ligand_from_file('crystal.pdbqt')
print('crystal score',v.score(),flush=True)
for name in ['native','drug']:
 v.set_ligand_from_file(name+'.pdbqt')
 print(name,'starting docking',flush=True)
 v.dock(exhaustiveness=16,n_poses=10)
 print(name,'docked energies',v.energies(),flush=True)
 v.write_poses(name+'_poses.pdbqt',n_poses=10,overwrite=True)
 if name=='native':
  poses=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file('native_poses.pdbqt',skip_typing=True))[0]
  print('native best RMSD',rdMolAlign.CalcRMS(Chem.RemoveHs(poses),native),flush=True)
