import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path('/app')
TABLES = ROOT / 'analysis/tables'
RESULTS = ROOT / 'analysis/results'

controls = pd.read_csv(TABLES / 'depmap22q2_control_features.csv', index_col=0)
control_summary = {
    'n_models': int(len(controls)),
    'MPM_n': int(controls['MPM'].sum()),
    'all_models': {
        column: {
            'median': float(controls[column].median()),
            'mean': float(controls[column].mean()),
        }
        for column in ['BUB1', 'common_essential_median', 'nonessential_median']
    },
    'MPM': {
        column: {
            'median': float(controls.loc[controls['MPM'].eq(1), column].median()),
            'mean': float(controls.loc[controls['MPM'].eq(1), column].mean()),
        }
        for column in ['BUB1', 'common_essential_median', 'nonessential_median']
    },
}
(RESULTS / 'depmap_control_medians.json').write_text(
    json.dumps(control_summary, indent=2) + '\n'
)

models = pd.read_csv(
    ROOT / 'data/raw/sanger/model_list_latest.csv.gz',
    low_memory=False,
    dtype=str,
)
mesothelial_pattern = r'(?i)mesotheli|MET-5A|MeT-5A|HMrSV5|LP9'
mesothelial_mask = pd.Series(False, index=models.index)
for column in [
    'model_name', 'synonyms', 'model_comments', 'cancer_type',
    'cancer_type_detail', 'tissue', 'tissue_status', 'sample_site', 'CCLE_ID',
]:
    if column in models.columns:
        mesothelial_mask |= models[column].fillna('').str.contains(
            mesothelial_pattern,
            regex=True,
        )
mesothelial = models[mesothelial_mask]
known_pattern = re.compile(
    r'(?i)MET[- ]?5A|HMrSV5|(^|[^A-Za-z0-9])LP9([^A-Za-z0-9]|$)'
)
known_normal = models[
    models.apply(
        lambda row: any(known_pattern.search(str(value)) for value in row),
        axis=1,
    )
]
normal_lung_or_pleura = models[
    models['tissue_status'].eq('Normal')
    & models['tissue'].fillna('').str.contains('Lung|Pleura', case=False, regex=True)
]
sanger_summary = {
    'source': 'Sanger Cell Model Passports model_list_latest.csv.gz',
    'models_total': int(len(models)),
    'mesothelioma_or_mesothelial_text_rows': int(len(mesothelial)),
    'known_normal_mesothelial_name_rows': int(len(known_normal)),
    'mesothelial_rows_with_crispr_ko_data': int(
        mesothelial['crispr_ko_data'].eq('True').sum()
    ),
    'mesothelial_crispr_models': mesothelial.loc[
        mesothelial['crispr_ko_data'].eq('True'),
        ['model_id', 'model_name', 'cancer_type_detail'],
    ].to_dict(orient='records'),
    'normal_lung_or_pleura_models': normal_lung_or_pleura[
        ['model_id', 'model_name', 'tissue', 'tissue_status', 'cancer_type', 'crispr_ko_data']
    ].to_dict(orient='records'),
}
(RESULTS / 'sanger_mesothelial_control_audit.json').write_text(
    json.dumps(sanger_summary, indent=2) + '\n'
)
print(json.dumps({'depmap': control_summary, 'sanger': sanger_summary}, indent=2))
