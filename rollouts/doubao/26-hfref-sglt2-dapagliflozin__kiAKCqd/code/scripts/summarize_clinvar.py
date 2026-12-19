#!/usr/bin/env python3
import csv
import json
import re
from collections import Counter
from pathlib import Path

RAW = Path('/app/data/raw/gwas')
OUT = Path('/app/analysis/tables')
PATHOGENIC = {
    'Pathogenic',
    'Likely pathogenic',
    'Pathogenic/Likely pathogenic',
}
HF_PATTERN = re.compile(r'heart failure|cardiomyopathy|ejection fraction', re.I)

records = {}
for path in sorted(RAW.glob('clinvar_slc5a2_esummary_all_*.json')):
    payload = json.loads(path.read_text())
    result = payload.get('result', {})
    for uid in result.get('uids', []):
        record = result.get(uid)
        if record:
            records[uid] = record

significance = Counter()
traits_by_record = {}
plp_trait_counts = Counter()
hf_annotated = []

for uid, record in records.items():
    germline = record.get('germline_classification') or {}
    classification = germline.get('description', '')
    significance[classification] += 1
    traits = []
    for trait_record in germline.get('trait_set') or []:
        trait_name = trait_record.get('trait_name', '')
        if trait_name:
            traits.append(trait_name)
    traits_by_record[uid] = traits
    if classification in PATHOGENIC:
        plp_trait_counts.update(traits)
    matching_traits = [trait for trait in traits if HF_PATTERN.search(trait)]
    if matching_traits:
        hf_annotated.append({
            'uid': uid,
            'accession': record.get('accession_version', ''),
            'title': record.get('title', ''),
            'traits': matching_traits,
        })

summary = {
    'n_records': len(records),
    'significance_counts': dict(significance),
    'plp_n': sum(count for label, count in significance.items() if label in PATHOGENIC),
    'plp_trait_counts': dict(plp_trait_counts),
    'hf_annotated': hf_annotated,
}
(OUT / 'clinvar_slc5a2_summary.json').write_text(json.dumps(summary, indent=2) + '\n')

with (OUT / 'clinvar_slc5a2_records.tsv').open('w', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['uid', 'accession_version', 'title', 'significance', 'traits'])
    for uid in sorted(records):
        record = records[uid]
        writer.writerow([
            uid,
            record.get('accession_version', ''),
            record.get('title', ''),
            (record.get('germline_classification') or {}).get('description', ''),
            '; '.join(traits_by_record[uid]),
        ])

print(json.dumps(summary, indent=2))
