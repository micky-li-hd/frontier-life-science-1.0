import gzip
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.formula.api as smf

ROOT = Path('/app/analysis')
DATA = ROOT / 'raw/GSE352490'
DATA.mkdir(parents=True, exist_ok=True)
records = json.loads((ROOT / 'metadata/GSE352490_samples.json').read_text())

def download(url):
    url = url.replace('ftp://', 'https://')
    destination = DATA / url.rsplit('/', 1)[-1]
    if not destination.exists() or destination.stat().st_size == 0:
        response = requests.get(url, timeout=180)
        response.raise_for_status()
        destination.write_bytes(response.content)
    return destination

sample_rows = []
cell_type_rows = []
gene_rows = []
for record in records:
    matrix_path = None
    metadata_path = None
    for url in record['urls']:
        if url.endswith('cell_feature_matrix.h5'):
            matrix_path = download(url)
        elif url.endswith('cell_metadata.csv.gz'):
            metadata_path = download(url)
    if matrix_path is None or metadata_path is None:
        raise RuntimeError(f'Missing matrix/metadata for {record["gsm"]}')
    donor = re.search(r'(SD\d+_\d+)', matrix_path.name).group(1).replace('_', '-')
    stage = int(re.search(r'LATE stage (\d)', record['title']).group(1))
    slide = int(re.search(r'block (\d+)', record.get('slide block', '')).group(1))
    sex = record.get('Sex', '')
    age_text = record.get('age', '')
    age = float(age_text) if age_text else np.nan
    metadata = pd.read_csv(metadata_path)
    with h5py.File(matrix_path, 'r') as handle:
        feature_names = np.array([value.decode() for value in handle['matrix/features/name'][:]])
        barcodes = np.array([value.decode() for value in handle['matrix/barcodes'][:]])
        shape = tuple(handle['matrix/shape'][:])
        counts = np.zeros(shape, dtype=np.int32)
        indices = handle['matrix/indices'][:]
        indptr = handle['matrix/indptr'][:]
        values = handle['matrix/data'][:]
        for column in range(shape[1]):
            start, end = indptr[column], indptr[column + 1]
            counts[indices[start:end], column] = values[start:end]
    barcode_to_index = {barcode: index for index, barcode in enumerate(barcodes)}
    metadata['matrix_index'] = metadata['cell_id'].map(barcode_to_index)
    if metadata['matrix_index'].isna().any():
        raise RuntimeError(f'Barcode mismatch for {donor}')
    qc = metadata['qc_pass'].fillna(False).astype(bool).to_numpy()
    depth_ok = metadata['celltype_depth_ok_nCount_ge6'].fillna(False).astype(bool).to_numpy()
    qc_indices = metadata.loc[qc, 'matrix_index'].to_numpy(dtype=int)
    qc_counts = counts[:, qc_indices]
    totals = qc_counts.sum(axis=1)
    total_umis = int(qc_counts.sum())
    valid = qc & depth_ok & metadata['celltype'].notna().to_numpy()
    valid_indices = metadata.loc[valid, 'matrix_index'].to_numpy(dtype=int)
    sample_rows.append({'gsm': record['gsm'], 'donor': donor, 'stage': stage,
                        'late_group': 'high' if stage >= 2 else 'stage0', 'slide': slide,
                        'sex': sex, 'age': age, 'n_qc_cells': int(qc.sum()),
                        'n_typed_cells': int(valid.sum()), 'total_umis': total_umis})
    for cell_type in sorted(metadata.loc[valid, 'celltype'].unique()):
        type_mask = valid & (metadata['celltype'].to_numpy() == cell_type)
        type_indices = metadata.loc[type_mask, 'matrix_index'].to_numpy(dtype=int)
        type_counts = counts[:, type_indices]
        cell_type_rows.append({'donor': donor, 'stage': stage, 'slide': slide,
                               'celltype': cell_type, 'n_cells': len(type_indices),
                               'total_umis': int(type_counts.sum())})
        for gene in ['IFITM3', 'OAS3']:
            gene_index = int(np.where(feature_names == gene)[0][0])
            gene_rows.append({'donor': donor, 'stage': stage, 'slide': slide,
                              'celltype': cell_type, 'gene': gene,
                              'counts': int(type_counts[gene_index].sum()),
                              'umis': int(type_counts.sum())})
    for gene_index, gene in enumerate(feature_names):
        gene_rows.append({'donor': donor, 'stage': stage, 'slide': slide,
                          'celltype': 'ALL_QC', 'gene': gene,
                          'counts': int(totals[gene_index]), 'umis': total_umis})

samples = pd.DataFrame(sample_rows)
cell_types = pd.DataFrame(cell_type_rows)
gene_counts = pd.DataFrame(gene_rows)
samples.to_csv(ROOT / 'results/xenium_sample_qc.csv', index=False)
cell_types.to_csv(ROOT / 'results/xenium_celltype_totals.csv', index=False)
gene_counts.to_csv(ROOT / 'results/xenium_pseudobulk_counts.csv', index=False)

all_counts = gene_counts[gene_counts['celltype'] == 'ALL_QC'].copy()
all_counts['log_cpm'] = np.log2((all_counts['counts'] + 0.5) / (all_counts['umis'] + 1) * 1e6)
ifn = all_counts[all_counts['gene'].isin(['IFITM3', 'OAS3'])].pivot(index='donor', columns='gene', values='log_cpm')
analysis = samples.merge(ifn.reset_index(), on='donor', validate='one_to_one')
analysis['ifn_score'] = analysis[['IFITM3', 'OAS3']].mean(axis=1)
analysis['high'] = (analysis['late_group'] == 'high').astype(int)
analysis.to_csv(ROOT / 'results/xenium_donor_ifn.csv', index=False)

print('Donor/slide/cell summaries')
print(samples.to_string(index=False))
print('\nCell types total cells')
print(cell_types.groupby('celltype')['n_cells'].sum().sort_values(ascending=False).to_string())

results = []
for outcome in ['IFITM3', 'OAS3', 'ifn_score']:
    formula = f'{outcome} ~ high + C(slide)'
    fit = smf.ols(formula, data=analysis).fit(cov_type='HC3')
    coefficient = fit.params['high']
    confidence = fit.conf_int().loc['high']
    results.append({'outcome': outcome, 'model': formula, 'n': len(analysis),
                    'high_minus_stage0_log2': coefficient, 'ci_low': confidence[0],
                    'ci_high': confidence[1], 'p_hc3': fit.pvalues['high'],
                    'r_squared': fit.rsquared})
    slide_means = analysis.groupby(['slide', 'late_group'])[outcome].mean().unstack()
    differences = slide_means['high'] - slide_means['stage0']
    t_test = stats.ttest_1samp(differences, 0)
    wilcoxon = stats.wilcoxon(differences, alternative='two-sided')
    print(f'\n{outcome}: adjusted high-stage effect={coefficient:.3f} log2, '
          f'95% CI {confidence[0]:.3f} to {confidence[1]:.3f}, HC3 p={fit.pvalues["high"]:.5g}')
    print(' within-slide differences:', ' '.join(f'{value:.3f}' for value in differences))
    print(f' paired-slide t p={t_test.pvalue:.5g}; Wilcoxon p={wilcoxon.pvalue:.5g}')
    results[-1].update({'slide_paired_t_p': t_test.pvalue, 'slide_wilcoxon_p': wilcoxon.pvalue,
                        'slide_differences': json.dumps(differences.to_dict())})

# Exploratory all-gene donor-level screen with the same slide-adjusted model.
screen_rows = []
for gene, gene_frame in all_counts.groupby('gene'):
    gene_analysis = analysis[['donor', 'stage', 'late_group', 'slide', 'high']].merge(
        gene_frame[['donor', 'log_cpm']], on='donor', validate='one_to_one')
    fit = smf.ols('log_cpm ~ high + C(slide)', data=gene_analysis).fit(cov_type='HC3')
    screen_rows.append({'gene': gene, 'effect_log2': fit.params['high'], 'p_hc3': fit.pvalues['high']})
screen = pd.DataFrame(screen_rows)
screen['p_bh'] = stats.false_discovery_control(screen['p_hc3'], method='bh') if hasattr(stats, 'false_discovery_control') else np.nan
screen = screen.sort_values('p_hc3')
screen.to_csv(ROOT / 'results/xenium_all_gene_screen.csv', index=False)
pd.DataFrame(results).to_csv(ROOT / 'results/xenium_ifn_tests.csv', index=False)
print('\nTop exploratory genes')
print(screen.head(20).to_string(index=False))
