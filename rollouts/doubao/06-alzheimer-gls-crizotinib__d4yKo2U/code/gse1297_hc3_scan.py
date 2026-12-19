#!/usr/bin/env python3
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st
from statsmodels.stats.multitest import multipletests


root = Path('/app')
res = root / 'analysis/results'
expr = pd.read_pickle(root / 'analysis/cache/GSE1297_gene_expression.pkl')
meta = pd.read_csv(res / 'GSE1297_analysis_metadata.tsv', sep='\t', index_col=0)
predictors = ['braak_actual', 'age', 'sexM', 'pmi']
work = meta[predictors].apply(pd.to_numeric, errors='coerce').dropna()
ids = work.index
xdf = work.copy()
xdf.insert(0, 'const', 1.0)
x = xdf.to_numpy(float)
y = expr.loc[:, ids].to_numpy(float)
finite = np.isfinite(y).all(axis=1)
y = y[finite]
genes = expr.index[finite]

xtx_inv = np.linalg.pinv(x.T @ x)
beta_all = xtx_inv @ x.T @ y.T
resid = y.T - x @ beta_all
hat = np.sum((x @ xtx_inv) * x, axis=1)
term = predictors[0]
term_index = list(xdf.columns).index(term)
z = x @ xtx_inv[:, term_index]
weights = resid ** 2 / (1 - hat[:, None]) ** 2
variance = np.sum(z[:, None] ** 2 * weights, axis=0)
se = np.sqrt(np.maximum(variance, 1e-30))
beta = beta_all[term_index]
tval = beta / se
df = len(ids) - x.shape[1]
pval = 2 * st.t.sf(np.abs(tval), df)
qval = multipletests(pval, method='fdr_bh')[1]
scan = pd.DataFrame({'gene': genes, 'n': len(ids), 'beta': beta, 'se': se, 't': tval, 'p': pval, 'q': qval})
scan.to_csv(res / 'GSE1297_braak_HC3_transcriptome.tsv.gz', sep='\t', index=False, compression='gzip')
print('genes', len(scan), 'n', len(ids))
print(scan[scan.gene == 'GLS'].to_string(index=False))
print('FDR<0.05 genes', int((scan.q < 0.05).sum()))
print('smallest q\n', scan.nsmallest(10, 'q')[['gene', 'beta', 'p', 'q']].to_string(index=False))
