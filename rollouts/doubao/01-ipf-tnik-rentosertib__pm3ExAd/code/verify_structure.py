#!/usr/bin/env python3
import gzip
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import gemmi

ROOT = Path('/app')
DATA = ROOT / 'analysis/data'
OUT = ROOT / 'analysis/output'

properties = json.load(open(ROOT / 'analysis/logs/rentosertib_properties.json'))
pubchem = properties['PropertyTable']['Properties'][0]
entry = json.load(open(ROOT / 'analysis/logs/rcsb_8zml.json'))
structure = gemmi.read_structure(str(DATA / 'pdb/8zml.cif'))
chain_results = {}
for chain in structure[0]:
    ligands = [residue for residue in chain if residue.name == 'A1D8H']
    if not ligands:
        continue
    ligand = ligands[0]
    atom_occupancies = [atom.occ for atom in ligand]
    contacts = []
    for residue_number, residue_name, protein_atom, ligand_atom in [
        (108, 'CYS', 'N', 'O01'),
        (54, 'LYS', 'NZ', 'N27'),
    ]:
        residue = next(
            residue for residue in chain
            if residue.seqid.num == residue_number and residue.name == residue_name
        )
        distance = residue.find_atom(protein_atom, '*').pos.dist(
            ligand.find_atom(ligand_atom, '*').pos
        )
        contacts.append({
            'protein_residue': residue_name,
            'protein_residue_number': residue_number,
            'protein_atom': protein_atom,
            'ligand_atom': ligand_atom,
            'distance_angstrom': float(distance),
        })
    polymer = [residue for residue in chain if residue.het_flag == 'A']
    chain_results[chain.name] = {
        'modeled_polymer_range': [polymer[0].seqid.num, polymer[-1].seqid.num],
        'ligand_residue_number': ligand.seqid.num,
        'ligand_atom_count': len(ligand),
        'ligand_atom_occupancies': sorted(set(float(value) for value in atom_occupancies)),
        'contacts': contacts,
    }

validation_root = ET.parse(gzip.open(DATA / 'pdb/8zml_validation.xml.gz')).getroot()
validation = []
for element in validation_root.iter('ModelledSubgroup'):
    attributes = element.attrib
    if attributes.get('resname') != 'A1D8H':
        continue
    validation.append({
        'chain': attributes['chain'],
        'resnum': int(attributes['resnum']),
        'rscc': float(attributes['rscc']),
        'rsr': float(attributes['rsr']),
        'mean_b_owab': float(attributes['owab']),
        'average_occupancy': float(attributes['avgoccu']),
        'atoms_in_density_fit': int(attributes['NatomsEDS']),
    })

alignment = json.load(open(OUT / 'structural_alignment.json'))
ligand_record = (DATA / 'pdb/A1D8H.cif').read_text()
pdb_inchikeys = re.findall(r'[A-Z]{14}-[A-Z]{10}-[A-Z]', ligand_record)
assert pubchem['InChIKey'] in pdb_inchikeys
result = {
    'rentosertib_pubchem': {
        'cid': pubchem['CID'],
        'title': pubchem['Title'],
        'formula': pubchem['MolecularFormula'],
        'inchikey': pubchem['InChIKey'],
        'connectivity_smiles': pubchem['ConnectivitySMILES'],
    },
    'pdb': '8ZML',
    'experimental_method': entry['exptl'][0]['method'],
    'resolution_angstrom': entry['rcsb_entry_info']['resolution_combined'][0],
    'mmcif_ligand_identity': {
        'component_id': 'A1D8H',
        'name': 'Rentosertib',
        'synonym': 'INS018_055',
        'formula': 'C27 H30 F N7 O',
        'inchikey': pubchem['InChIKey'],
    },
    'chains': chain_results,
    'wwpdb_ligand_validation': validation,
    'anp_7xzr_superposition': alignment,
    'interpretation': (
        'Experimental coordinates establish a direct rentosertib-TNIK kinase-domain complex. '
        'ANP-site overlap supports ATP competition as a hypothesis, not measured competitive kinetics.'
    ),
}
with open(OUT / 'target_drug_evidence.json', 'w') as output_file:
    json.dump(result, output_file, indent=2)
print(json.dumps(result, indent=2))
