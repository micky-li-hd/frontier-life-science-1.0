import json
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from rdkit import Chem

ROOT = Path('/app/analysis')
pubchem = json.loads((ROOT / 'raw/deucravacitinib_pubchem_properties.json').read_text())['PropertyTable']['Properties'][0]
drug = Chem.MolFromMolFile(str(ROOT / 'raw/deucravacitinib.sdf'), removeHs=False)
connectivity = Chem.MolFromSmiles(pubchem['ConnectivitySMILES'])
reference = Chem.MolFromSmiles('CNC(=O)c1nnc(NC(=O)C2CC2)cc1Nc3cccc(c4ncn(C)n4)c3OC')
identity = {
    'pubchem_cid': pubchem['CID'],
    'pubchem_isotopic_smiles': pubchem['SMILES'],
    'pubchem_connectivity_smiles': pubchem['ConnectivitySMILES'],
    'pubchem_inchikey': pubchem['InChIKey'],
    'rdkit_connectivity_inchikey': Chem.MolToInchiKey(connectivity),
    'deposited_LB7_inchikey_from_cif': 'BZZKEPGENYLQSC-UHFFFAOYSA-N',
    'canonical_smiles_match': Chem.MolToSmiles(connectivity) == Chem.MolToSmiles(reference),
    'deuterium_count_in_pubchem_sdf': sum(atom.GetIsotope() == 2 for atom in drug.GetAtoms()),
    'interpretation': 'Same heavy-atom connectivity; LB7 is the non-deuterated N-methyl isotopologue. X-ray does not establish deuterium identity.'
}

parser = PDBParser(QUIET=True)
structure = parser.get_structure('6NZP', str(ROOT / 'raw/6NZP.pdb'))
model = structure[0]
chain_results = []
for chain in model:
    ligands = [res for res in chain if res.id[0] == 'H_LB7' or res.get_resname() == 'LB7']
    for ligand in ligands:
        ligand_atoms = [atom for atom in ligand if atom.element != 'H']
        protein_residues = [res for res in chain if res.id[0] == ' ']
        contacts = {}
        polar_pairs = []
        for residue in protein_residues:
            residue_atoms = [atom for atom in residue if atom.element != 'H']
            minimum = float('inf')
            for atom in residue_atoms:
                for lig_atom in ligand_atoms:
                    distance = float(np.linalg.norm(atom.coord - lig_atom.coord))
                    minimum = min(minimum, distance)
                    if (atom.element in {'N', 'O'} and lig_atom.element in {'N', 'O'}
                            and distance <= 3.5):
                        polar_pairs.append({'protein': f'{residue.get_resname()}{residue.id[1]}:{atom.name}',
                                            'ligand': lig_atom.name, 'distance_A': round(distance, 3)})
            if minimum <= 4.5:
                contacts[residue.id[1]] = {'residue': residue.get_resname(),
                                           'minimum_heavy_atom_distance_A': round(minimum, 3)}
        chain_results.append({'chain': chain.id, 'ligand_resseq': ligand.id[1],
                              'ligand_heavy_atoms': len(ligand_atoms),
                              'contact_residue_count': len(contacts),
                              'contacts_within_4_5A': contacts,
                              'protein_ligand_N_O_pairs_within_3_5A': sorted(polar_pairs, key=lambda x: x['distance_A'])})

result = {'identity': identity, 'pdb': '6NZP', 'resolution_A': 2.35,
          'uniprot': 'P29597', 'construct_residues_from_DBREF': [575, 869],
          'chain_results': chain_results}
(ROOT / 'results/target_engagement_checks.json').write_text(json.dumps(result, indent=2))
print(json.dumps(identity, indent=2))
for chain in chain_results:
    print(f"\nChain {chain['chain']}: {chain['ligand_heavy_atoms']} ligand heavy atoms, "
          f"{chain['contact_residue_count']} residues within 4.5 A")
    print('Contacts:', ', '.join(f"{v['residue']}{pos}({v['minimum_heavy_atom_distance_A']:.2f})"
                                for pos, v in chain['contacts_within_4_5A'].items()))
    print('N/O pairs <=3.5 A:')
    for pair in chain['protein_ligand_N_O_pairs_within_3_5A']:
        print(f"  {pair['protein']} -- {pair['ligand']}: {pair['distance_A']:.2f} A")
