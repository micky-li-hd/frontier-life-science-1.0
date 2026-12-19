#!/usr/bin/env python3
"""Verify TTR sequence and cardiac provenance in ex-vivo fibril structures."""
import hashlib
import json
import re
from pathlib import Path

import gemmi
import pandas as pd
from Bio import Align

ROOT = Path('/app/analysis')
RAW = ROOT / 'raw'
OUT = ROOT / 'processed'
FIBRIL = RAW / 'fibril'
CIF = FIBRIL / 'cif'

reference_full = json.loads((RAW / 'uniprot_P02766.json').read_text())['sequence']['value']
reference_mature = reference_full[20:]
aligner = Align.PairwiseAligner()
aligner.mode = 'local'
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5


def align_mismatches(sequence, global_alignment=False):
    aligner.mode = 'global' if global_alignment else 'local'
    alignment = aligner.align(reference_mature, sequence)[0]
    mismatches = []
    covered = 0
    covered_ref_positions = set()
    for (ref_start, ref_end), (query_start, query_end) in zip(*alignment.aligned):
        for offset in range(ref_end - ref_start):
            ref_index = ref_start + offset
            query_index = query_start + offset
            covered += 1
            covered_ref_positions.add(ref_index)
            if reference_mature[ref_index] != sequence[query_index]:
                mismatches.append({
                    'mature_position': int(ref_index + 1),
                    'reference': reference_mature[ref_index],
                    'observed': sequence[query_index],
                })
    if global_alignment and covered_ref_positions:
        first = min(covered_ref_positions)
        last = max(covered_ref_positions)
        for ref_index in range(first, last + 1):
            if ref_index not in covered_ref_positions:
                mismatches.append({
                    'mature_position': int(ref_index + 1),
                    'reference': reference_mature[ref_index],
                    'observed': 'DEL',
                })
    aligner.mode = 'local'
    return mismatches, covered


entity_rows = []
for path in sorted(FIBRIL.glob('*_entry.json')):
    pdb = path.name.split('_')[0]
    entry = json.loads(path.read_text())
    polymer_path = FIBRIL / f'{pdb}_polymer1.json'
    if not polymer_path.exists():
        continue
    polymer = json.loads(polymer_path.read_text())
    sequence = polymer.get('entity_poly', {}).get('pdbx_seq_one_letter_code_can', '').replace('\n', '')
    mismatches, covered = align_mismatches(sequence[20:] if sequence.startswith(reference_full[:20]) else sequence, global_alignment=True)
    source = (polymer.get('entity_src_nat') or [{}])[0]
    tissue = source.get('tissue') or source.get('pdbx_organ') or ''
    title = entry.get('struct', {}).get('title', '')
    entity_rows.append({
        'pdb_id': pdb,
        'title': title,
        'tissue_field': tissue,
        'explicit_cardiac_tissue_field': bool(tissue and any(x in tissue.lower() for x in ['heart', 'cardiac'])),
        'title_mentions_cardiac_or_heart': any(x in title.lower() for x in ['cardiac', 'heart']),
        'sequence_length': len(sequence),
        'aligned_mature_residues': covered,
        'variants_from_entity_sequence': ';'.join(
            f"{m['reference']}{m['mature_position']}{m['observed']}" for m in mismatches
        ) or 'WT',
        'resolution_A': (entry.get('rcsb_entry_info', {}).get('resolution_combined') or [None])[0],
        'method': (entry.get('exptl') or [{}])[0].get('method', ''),
        'emdb_ids': '|'.join(entry.get('rcsb_entry_container_identifiers', {}).get('emdb_ids', [])),
    })

entity_df = pd.DataFrame(entity_rows)
entity_df.to_csv(OUT / 'cardiac_fibril_entity_audit.tsv', sep='\t', index=False)

coordinate_rows = []
for path in sorted(CIF.glob('*.cif.gz')):
    pdb = path.name.split('.')[0]
    block = gemmi.cif.read(str(path)).sole_block()
    structure = gemmi.make_structure_from_block(block)
    chain_sequences = []
    chain_lengths = []
    for chain in structure[0]:
        residues = [r for r in chain if r.het_flag == 'A']
        if not residues:
            continue
        sequence = ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in residues)
        chain_sequences.append(sequence)
        chain_lengths.append(len(residues))
    if not chain_sequences:
        continue
    mismatch_sets = []
    coverages = []
    for sequence in chain_sequences:
        mismatches, covered = align_mismatches(sequence)
        mismatch_sets.append(tuple(f"{m['reference']}{m['mature_position']}{m['observed']}" for m in mismatches))
        coverages.append(covered)
    consensus_mismatches = max(set(mismatch_sets), key=mismatch_sets.count)
    first_sequence = chain_sequences[0]
    coordinate_rows.append({
        'pdb_id': pdb,
        'n_protein_chains': len(chain_sequences),
        'chain_residue_min': min(chain_lengths),
        'chain_residue_max': max(chain_lengths),
        'aligned_mature_residues_first_chain': coverages[0],
        'variants_from_ATOM_sequence': ';'.join(consensus_mismatches) or 'WT',
        'all_chains_same_mismatch_set': len(set(mismatch_sets)) == 1,
        'first_chain_sha256': hashlib.sha256(first_sequence.encode()).hexdigest(),
    })

coordinate_df = pd.DataFrame(coordinate_rows)
coordinate_df.to_csv(OUT / 'cardiac_fibril_coordinate_audit.tsv', sep='\t', index=False)

wt_cardiac = entity_df[
    (entity_df.variants_from_entity_sequence == 'WT')
    & (entity_df.title_mentions_cardiac_or_heart | entity_df.explicit_cardiac_tissue_field)
]
variant_cardiac = entity_df[
    (entity_df.variants_from_entity_sequence != 'WT')
    & (entity_df.title_mentions_cardiac_or_heart | entity_df.explicit_cardiac_tissue_field)
]

# Check downloaded EMDB sample JSON for donor-age-like fields without reading publication text.
age_observations = []
for path in FIBRIL.glob('EMD-*_emdb.json'):
    data = json.loads(path.read_text())
    found = []
    def walk(value, key_path=''):
        if isinstance(value, dict):
            for key, child in value.items():
                if re.search(r'(^|_)(age|ages)(_|$)', key.lower()):
                    found.append({'path': f'{key_path}.{key}', 'value': child})
                walk(child, f'{key_path}.{key}')
        elif isinstance(value, list):
            for index, child in enumerate(value):
                walk(child, f'{key_path}[{index}]')
    walk(data)
    age_observations.append({'emdb_id': path.name.split('_')[0], 'age_fields': found})

summary = {
    'candidate_entries_audited': int(len(entity_df)),
    'WT_cardiac_or_heart_entries': wt_cardiac.pdb_id.tolist(),
    'WT_cardiac_entries_with_explicit_tissue_field': entity_df.loc[
        (entity_df.variants_from_entity_sequence == 'WT') & entity_df.explicit_cardiac_tissue_field,
        'pdb_id',
    ].tolist(),
    'WT_sequence_and_explicit_WT_title_entries': entity_df.loc[
        (entity_df.variants_from_entity_sequence == 'WT')
        & entity_df.title.str.contains(r'wild-type|\bWT\b', case=False, regex=True),
        'pdb_id',
    ].tolist(),
    'title_sequence_discrepancies': entity_df.loc[
        (entity_df.pdb_id == '9NNN') & (entity_df.variants_from_entity_sequence == 'WT'),
        ['pdb_id', 'title', 'variants_from_entity_sequence'],
    ].to_dict('records'),
    'variant_cardiac_or_heart_entries': variant_cardiac[[
        'pdb_id', 'variants_from_entity_sequence'
    ]].to_dict('records'),
    'coordinate_audits': coordinate_rows,
    'emdb_age_field_check': age_observations,
    'aging_limit': 'No donor-age comparison or age-at-onset variable is present in these structural records; WT cardiac deposition does not establish that aging causes it.',
}
(OUT / 'cardiac_fibril_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
