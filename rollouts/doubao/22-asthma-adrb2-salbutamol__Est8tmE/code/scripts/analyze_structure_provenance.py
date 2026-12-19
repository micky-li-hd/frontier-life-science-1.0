#!/usr/bin/env python3
"""Extract structure method, resolution, mutations, and source organisms."""
from pathlib import Path
import json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

DATA = Path('/app/analysis/data')
OUT = Path('/app/analysis/results')
out = {}
for pdb in ['2Y04', '6H7M', '7DHI']:
    cif = MMCIF2Dict(str(DATA / f'{pdb}.cif'))
    entry = json.loads((DATA / f'rcsb_{pdb}_entry.json').read_text())
    record = {}
    for key in [
        '_entity.id',
        '_entity.pdbx_description',
        '_entity.pdbx_mutation',
        '_entity_src_gen.entity_id',
        '_entity_src_gen.pdbx_gene_src_scientific_name',
        '_entity_src_gen.gene_src_common_name',
        '_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id',
    ]:
        if key in cif:
            record[key] = cif[key]
    info = entry['rcsb_entry_info']
    record['resolution_combined'] = info.get('resolution_combined')
    record['experimental_method'] = info.get('experimental_method')
    out[pdb] = record
(OUT / 'structure_provenance.json').write_text(json.dumps(out, indent=2) + '\n')
print(json.dumps(out, indent=2))
