import contextlib
import io
import runpy
from pathlib import Path

import pandas as pd

with contextlib.redirect_stdout(io.StringIO()):
    gcst = runpy.run_path('/app/analysis/scripts/analyze_gcst_replication.py')
merge = gcst['merge']
windows = [
    (27000000, 27700000, 'tested_region'),
    (27213462, 27465558, 'gene_pm250kb'),
    (27330000, 27375000, 'common_asthma_isoform_window'),
    (27340000, 27365000, 'isoform_lead_25kb'),
    (27200000, 27330000, 'total_eqtl_lead_side'),
    (27330000, 27350000, 'common_80kb'),
]
rows = []
for path in sorted(Path('/app/analysis/data').glob('eqtl_*.parquet.tsv')):
    name = path.name
    if 'IL21R' in name or not name.endswith(('.tsv', '.parquet.tsv')):
        continue
    label = name.removeprefix('eqtl_').replace('_IL4R.r8.parquet.tsv', '').replace('_IL4R.parquet.tsv', '').replace('_IL4R.tsv', '')
    try:
        e = pd.read_csv(path, sep='\t', low_memory=False)
        if 'molecular_trait_id' not in e or 'beta' not in e:
            continue
        e = e[(e.molecular_trait_id == 'ENSG00000077238') |
              (e.get('gene_id', pd.Series(dtype=str)) == 'ENSG00000077238')]
        if not len(e):
            continue
        m = merge(e)
        if not len(m):
            continue
        top = m.nsmallest(1, 'e_p').iloc[0]
        print('\n', label, 'merged', len(m), 'top', top.e_rsid, top.e_p)
        for start, end, window in windows:
            d = m[(m.position >= start) & (m.position <= end)].drop_duplicates('position')
            if len(d) < 30:
                continue
            result = gcst['coloc'](d.e_beta, d.e_se, d.g_beta, d.g_se)
            idx = result.pop('top_shared_index')
            r = d.iloc[idx]
            result.update({'dataset': label, 'window': window, 'nsnps': len(d),
                           'top_rsid': r.e_rsid, 'top_position': int(r.position),
                           'top_e_p': r.e_p, 'top_g_p': r.g_p})
            rows.append(result)
    except Exception as exc:
        print('ERROR', label, repr(exc))
out = pd.DataFrame(rows)
out.to_csv('/app/analysis/results/coloc_all_il4r_contexts_gcst.tsv', sep='\t', index=False)
print('\nSUMMARY: best H4 window per dataset')
for dataset, frame in out.groupby('dataset'):
    r = frame.sort_values('PP.H4', ascending=False).iloc[0]
    print(dataset, 'best', r.window, 'n', r.nsnps,
          'H3', f"{r['PP.H3']:.4g}", 'H4', f"{r['PP.H4']:.4g}",
          'top', r.top_rsid, 'e_p', f'{r.top_e_p:.3g}', 'g_p', f'{r.top_g_p:.3g}')
