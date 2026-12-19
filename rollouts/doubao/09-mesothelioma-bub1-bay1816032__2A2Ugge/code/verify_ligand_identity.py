import json
import re
from pathlib import Path


ROOT = Path('/app')
component_path = ROOT / 'data/raw/rcsb6f7b/CVQ.cif'
pubchem_path = ROOT / 'data/raw/pubchem/BAY-1816032_identity.json'
output_path = ROOT / 'analysis/results/ligand_identity.json'

component_text = component_path.read_text()
key_match = re.search(
    r'^CVQ\s+InChIKey\s+InChI\s+1\.03\s+(\S+)',
    component_text,
    flags=re.MULTILINE,
)
formula_match = re.search(
    r'^_chem_comp\.formula\s+"([^"]+)"',
    component_text,
    flags=re.MULTILINE,
)
if key_match is None or formula_match is None:
    raise RuntimeError('Could not parse CVQ identity from the RCSB component CIF')

pubchem = json.loads(pubchem_path.read_text())['PropertyTable']['Properties'][0]
rcsb_inchikey = key_match.group(1)
pubchem_inchikey = pubchem['InChIKey']
result = {
    'rcsb_component': 'CVQ',
    'rcsb_formula': formula_match.group(1),
    'rcsb_inchikey': rcsb_inchikey,
    'pubchem_cid': pubchem['CID'],
    'pubchem_title': pubchem['Title'],
    'pubchem_formula': pubchem['MolecularFormula'],
    'pubchem_inchikey': pubchem_inchikey,
    'inchikey_match': rcsb_inchikey == pubchem_inchikey,
    'formula_match': formula_match.group(1).replace(' ', '') == pubchem['MolecularFormula'],
}
output_path.write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
if not (result['inchikey_match'] and result['formula_match']):
    raise SystemExit('Ligand identity mismatch')
