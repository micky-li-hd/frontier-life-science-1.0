import json
from pathlib import Path
import pandas as pd

DATA = Path('/app/analysis/data')
OUT = Path('/app/analysis/results')
s = pd.read_csv(DATA / 'E-GEOD-5281.sdrf.txt', sep='\t', dtype=str)
disease = 'Characteristics[disease]'
amount = 'Comment [sample amount]'
description = 'Comment [Sample_description_2]'
table = pd.crosstab(s[disease], s[amount])
table.to_csv(OUT / 'GSE5281_disease_by_sample_amount.tsv', sep='\t')
description_table = pd.crosstab(s[disease], s[description])
description_table.to_csv(OUT / 'GSE5281_disease_by_sample_description.tsv', sep='\t')
summary = {
    'n_arrays': int(len(s)),
    'disease_by_amount': {str(k): int(v) for k, v in s.groupby([disease, amount]).size().items()},
    'disease_by_description': {str(k): int(v) for k, v in s.groupby([disease, description]).size().items()},
    'note': 'Disease and 10 ng versus 10 ug input are nearly completely confounded; no normal 10 ng array exists. AD and control sample descriptions also differ.'
}
with open(OUT / 'GSE5281_confounding_audit.json', 'w') as handle:
    json.dump(summary, handle, indent=2)
print(table.to_string())
print('\n', description_table.to_string())
print(json.dumps(summary, indent=2))
