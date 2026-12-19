import contextlib
import io
import runpy
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, '/app/analysis/scripts')
from coloc_analysis import coloc as coloc_abf

with contextlib.redirect_stdout(io.StringIO()):
    gcst = runpy.run_path('/app/analysis/scripts/analyze_gcst_replication.py')
    th2 = runpy.run_path('/app/analysis/scripts/analyze_th2_nathan.py')

merge = gcst['merge']
datasets = {}
for label, path in [
    ('GTEx_blood_total', '/app/analysis/data/eqtl_GTEx_v10_blood_QTD000356_IL4R.parquet.tsv'),
    ('OneK1K_TEM', '/app/analysis/data/eqtl_OneK1K_CD4_TEM_QTD000892_IL4R.parquet.tsv'),
]:
    e = pd.read_csv(path, sep='\t')
    e = e[(e.molecular_trait_id == 'ENSG00000077238') | (e.gene_id == 'ENSG00000077238')]
    datasets[label] = merge(e)
datasets['Nathan_Th2'] = th2['merged']['Nathan_Th2']
datasets['Th2_inverse_variance_meta'] = th2['merged']['Th2_inverse_variance_meta']

windows = {
    'tested_region': (27000000, 27700000),
    'gene_pm250kb': (27213462, 27465558),
    'common_80kb': (27330000, 27350000),
    'isoform_lead_25kb': (27340000, 27365000),
    'total_eqtl_lead_side': (27200000, 27330000),
}
rows = []
for label, frame in datasets.items():
    for window, (start, end) in windows.items():
        d = frame[(frame.position >= start) & (frame.position <= end)].drop_duplicates('position')
        if len(d) < 30:
            continue
        for w1 in [0.10, 0.15, 0.30]:
            for w2 in [0.10, 0.20, 0.40]:
                for p12 in [5e-6, 1e-5, 5e-5]:
                    result = coloc_abf(d.e_beta, d.e_se, d.g_beta, d.g_se,
                                       W1=w1**2, W2=w2**2, p12=p12)
                    rows.append({'dataset': label, 'window': window, 'nsnps': len(d),
                                 'W1sqrt': w1, 'W2sqrt': w2, 'p12': p12,
                                 'PP.H3': result['PP.H3'], 'PP.H4': result['PP.H4']})
out = pd.DataFrame(rows)
out.to_csv('/app/analysis/results/coloc_gcst_prior_sensitivity.tsv', sep='\t', index=False)
summary = out.groupby(['dataset', 'window', 'nsnps']).agg(
    H3_min=('PP.H3', 'min'), H3_median=('PP.H3', 'median'), H3_max=('PP.H3', 'max'),
    H4_min=('PP.H4', 'min'), H4_median=('PP.H4', 'median'), H4_max=('PP.H4', 'max'),
).reset_index()
summary.to_csv('/app/analysis/results/coloc_gcst_prior_sensitivity_summary.tsv', sep='\t', index=False)
print(summary.to_string(index=False, float_format=lambda x: f'{x:.4g}'))
