#!/usr/bin/env python3
import concurrent.futures
import csv
import json
import urllib.request
from pathlib import Path


root = Path('/app')
result_dir = root / 'analysis/results'
with (result_dir / 'uniprot_GLS.tsv').open() as handle:
    record = next(csv.DictReader(handle, delimiter='\t'))
pdbs = [pdb for pdb in record['PDB'].split(';') if pdb]
base = 'https://data.rcsb.org/rest/v1/core/'


def fetch(pdb):
    try:
        entry = json.load(urllib.request.urlopen(base + 'entry/' + pdb, timeout=45))
        ligands = []
        for entity_id in entry.get('rcsb_entry_container_identifiers', {}).get('non_polymer_entity_ids', []):
            entity = json.load(urllib.request.urlopen(base + f'nonpolymer_entity/{pdb}/{entity_id}', timeout=45))
            details = entity.get('pdbx_entity_nonpoly', {})
            ligands.append({
                'entity_id': entity_id,
                'comp_id': details.get('comp_id'),
                'name': details.get('name') or entity.get('rcsb_nonpolymer_entity', {}).get('pdbx_description'),
            })
        return {'pdb': pdb, 'ligands': ligands}
    except Exception as error:
        return {'pdb': pdb, 'error': str(error)}


with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
    entries = list(pool.map(fetch, pdbs))
(result_dir / 'rcsb_gls_entry_ligands.json').write_text(json.dumps(entries, indent=2))
errors = [entry for entry in entries if 'error' in entry]
hits = [
    entry for entry in entries
    if any(ligand.get('comp_id') == 'VGH' or 'crizotinib' in str(ligand.get('name', '')).lower()
           for ligand in entry.get('ligands', []))
]
print({'GLS_entries': len(entries), 'errors': len(errors), 'crizotinib_VGH_hits': hits})
