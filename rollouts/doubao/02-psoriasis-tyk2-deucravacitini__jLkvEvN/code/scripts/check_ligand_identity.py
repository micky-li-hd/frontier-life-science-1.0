#!/usr/bin/env python3
import json
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Descriptors

ROOT=Path('/app/analysis')
records=[]; graphs=[]
for name,path in [('pubchem_CID134821691',ROOT/'data/deucravacitinib_pubchem.sdf'),('PDB_LB7_ideal',ROOT/'data/LB7_ideal.sdf')]:
    mol=Chem.MolFromMolFile(str(path),removeHs=False)
    assert mol is not None
    isotopes=[(atom.GetIdx(),atom.GetSymbol(),atom.GetIsotope()) for atom in mol.GetAtoms() if atom.GetIsotope()]
    record={'name':name,'atoms':mol.GetNumAtoms(),'heavy_atoms':mol.GetNumHeavyAtoms(),
            'exact_mass_Da':Descriptors.ExactMolWt(mol),'isotopes':isotopes,
            'isomeric_inchikey':Chem.MolToInchiKey(mol)}
    for atom in mol.GetAtoms(): atom.SetIsotope(0)
    record['isotope_cleared_inchikey']=Chem.MolToInchiKey(mol)
    record['isotope_cleared_canonical_smiles']=Chem.MolToSmiles(Chem.RemoveHs(mol),isomericSmiles=False)
    records.append(record); graphs.append(mol)
records.append({'same_isotope_cleared_graph':
    records[0]['isotope_cleared_canonical_smiles']==records[1]['isotope_cleared_canonical_smiles'],
    'pubchem_substructure_match_LB7':graphs[0].HasSubstructMatch(graphs[1]),
    'LB7_substructure_match_pubchem':graphs[1].HasSubstructMatch(graphs[0])})
out=ROOT/'results/ligand_identity.json'
out.write_text(json.dumps(records,indent=2))
print(json.dumps(records,indent=2))
