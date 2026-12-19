#!/usr/bin/env python3
import csv
import gzip
import sys
from pathlib import Path
import pandas as pd

for path in sys.argv[1:]:
    acc = Path(path).name.split('_series_matrix')[0]
    values = {}
    with gzip.open(path, 'rt') as handle:
        for line in handle:
            if line.startswith('!series_matrix_table_begin'):
                break
            if line.startswith('!Sample_'):
                key, *vals = next(csv.reader([line], delimiter='\t', quotechar='"'))
                values.setdefault(key, []).append(vals)
    gsms = values['!Sample_geo_accession'][0]
    recs = []
    for i, gsm in enumerate(gsms):
        rec = {'gsm': gsm}
        for key, rows in values.items():
            if key == '!Sample_geo_accession':
                continue
            short = key.replace('!Sample_', '')
            rec[short] = rows[0][i] if len(rows) == 1 else '|'.join(row[i] for row in rows)
        for row in values.get('!Sample_characteristics_ch1', []):
            item = row[i]
            if ':' in item:
                tag, val = item.split(':', 1)
                rec[tag.strip()] = val.strip()
            else:
                rec.setdefault('characteristics_unparsed', []).append(item)
        recs.append(rec)
    df = pd.DataFrame(recs)
    out = Path('/app/analysis/results') / f'{acc}_full_metadata.tsv'
    df.to_csv(out, sep='\t', index=False)
    print(acc, df.shape, '->', out)
    print('columns:', df.columns.tolist())
    for col in df.columns:
        if any(term in col.lower() for term in ['braak', 'diagnosis', 'disease', 'cell', 'type', 'age', 'sex', 'region', 'rin', 'patient']):
            print(col, df[col].value_counts(dropna=False).head(25).to_dict())
