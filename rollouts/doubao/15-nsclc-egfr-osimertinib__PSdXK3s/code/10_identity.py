#!/usr/bin/env python3
import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path('/app')
OUT = ROOT / 'analysis/identity'
prism = json.load(open(ROOT / 'analysis/integrated/integrated_results.json'))['prism']['identity']
lines = (ROOT / 'data/pdb/YY3.cif').read_text().splitlines()
ccd_smiles = next(line.split('"')[1] for line in lines
                  if line.startswith('YY3 SMILES_CANONICAL CACTVS'))
ccd_inchikey = next(line.split()[4] for line in lines if line.startswith('YY3 InChIKey'))


def describe(label, smiles):
    mol = Chem.MolFromSmiles(smiles)
    return {'label': label, 'smiles': smiles, 'valid': mol is not None,
            'canonical_smiles': Chem.MolToSmiles(mol) if mol else None,
            'InChIKey': Chem.MolToInchiKey(mol) if mol else None,
            'formula': rdMolDescriptors.CalcMolFormula(mol) if mol else None}


a = describe('PRISM treatment metadata', prism['source_smiles'])
b = describe('PDB CCD YY3 CACTVS canonical SMILES', ccd_smiles)
result = {'PRISM_broad_id': prism['broad_id'], 'prism': a, 'ccd_YY3': b,
          'canonical_SMILES_equal': a['canonical_smiles'] == b['canonical_smiles'],
          'InChIKey_equal': a['InChIKey'] == b['InChIKey'],
          'ccd_reported_InChIKey': ccd_inchikey,
          'rdkit_InChIKey_matches_ccd_record': a['InChIKey'] == ccd_inchikey}
(OUT / 'identity_check.json').write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2))
