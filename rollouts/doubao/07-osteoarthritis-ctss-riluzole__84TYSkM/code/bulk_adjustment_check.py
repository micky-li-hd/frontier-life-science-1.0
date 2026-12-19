import json
from pathlib import Path

import pandas as pd
import statsmodels.formula.api as smf

RES = Path('/app/analysis/results')
meta = pd.read_csv(RES / 'bulk_sample_metadata.csv', index_col=0)
lognorm = pd.read_pickle(RES / 'bulk_lognormalized.pkl')
meta['CTSS'] = lognorm['CTSS']
immune = ['PTPRC', 'LYZ', 'C1QA', 'CD68']
for gene in immune:
    meta[gene] = lognorm[gene]
meta['immune_score'] = sum((meta[gene] - meta[gene].mean()) / meta[gene].std() for gene in immune) / len(immune)
rows = []
for name, formula in [('base', 'CTSS ~ C(condition) + C(batch)'), ('immune_score', 'CTSS ~ C(condition) + C(batch) + immune_score'), ('PTPRC', 'CTSS ~ C(condition) + C(batch) + PTPRC')]:
    fit = smf.ols(formula, data=meta).fit(cov_type='HC3')
    term = 'C(condition)[T.OA]'
    rows.append({'model': name, 'formula': formula, 'OA_beta_log2': fit.params[term], 'OA_p_HC3': fit.pvalues[term], 'R2': fit.rsquared})
result = pd.DataFrame(rows)
result.to_csv(RES / 'bulk_immune_adjustment_check.csv', index=False)
summary = json.loads((RES / 'bulk_summary.json').read_text())
summary['OLS_base_condition_beta'] = rows[0]['OA_beta_log2']
summary['OLS_base_condition_p'] = rows[0]['OA_p_HC3']
(RES / 'bulk_summary.json').write_text(json.dumps(summary, indent=2))
print(result.to_string(index=False))
