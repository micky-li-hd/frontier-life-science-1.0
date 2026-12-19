import json
from pathlib import Path

import pandas as pd

ROOT = Path('/app/analysis')
R = ROOT / 'results'


def candidate(path, dataset, gene, term, adjusted=True):
    frame = pd.read_csv(path, sep='\t')
    row = frame[(frame['gene'] == gene) & (frame['term'] == term) &
                (frame['adjusted_neuron'] == adjusted)]
    if dataset is not None:
        row = row[row['dataset'] == dataset]
    if len(row) != 1:
        raise ValueError((path, dataset, gene, term, adjusted, len(row)))
    row = row.iloc[0]
    keys = ['beta', 'se', 'ci_low', 'ci_high', 'p', 'n']
    for key in ['n_individuals', 'pairs']:
        if key in row and pd.notna(row[key]):
            keys.append(key)
    return {key: float(row[key]) for key in keys}


def main():
    out = {}
    out['GSE5281_MAPT_AD_unadjusted'] = candidate(R / 'GSE5281_candidate_effects.tsv', 'GSE5281', 'MAPT', 'AD', False)
    out['GSE5281_MAPT_AD_adjusted'] = candidate(R / 'GSE5281_candidate_effects.tsv', 'GSE5281', 'MAPT', 'AD', True)
    out['GSE5281_neuron_score_AD'] = candidate(R / 'GSE5281_candidate_effects.tsv', 'GSE5281', 'NEURON_SCORE', 'AD', False)
    out['GSE33000_MAPT_AD_unadjusted'] = candidate(R / 'GSE33000_candidate_effects.tsv', 'GSE33000', 'MAPT', 'AD', False)
    out['GSE33000_MAPT_AD_adjusted'] = candidate(R / 'GSE33000_candidate_effects.tsv', 'GSE33000', 'MAPT', 'AD', True)
    out['GSE33000_MAPT_HD_adjusted'] = candidate(R / 'GSE33000_candidate_effects.tsv', 'GSE33000', 'MAPT', 'HD', True)
    out['GSE33000_MAPT_AD_minus_HD_adjusted'] = candidate(R / 'GSE33000_candidate_effects.tsv', 'GSE33000', 'MAPT', 'AD_minus_HD', True)
    out['GSE33000_neuron_score_AD'] = candidate(R / 'GSE33000_candidate_effects.tsv', 'GSE33000', 'NEURON_SCORE', 'AD', False)
    out['GSE33000_neuron_score_HD'] = candidate(R / 'GSE33000_candidate_effects.tsv', 'GSE33000', 'NEURON_SCORE', 'HD', False)
    out['GSE48350_MAPT_braak_unadjusted'] = candidate(R / 'GSE48350_braak_effects.tsv', 'GSE48350_Braak', 'MAPT', 'braak', False)
    out['GSE48350_MAPT_braak_adjusted'] = candidate(R / 'GSE48350_braak_effects.tsv', 'GSE48350_Braak', 'MAPT', 'braak', True)
    out['GSE48350_MAPT_mmse_adjusted'] = candidate(R / 'GSE48350_mmse_effects.tsv', 'GSE48350_MMSE', 'MAPT', 'mmse', True)
    matched = pd.read_csv(R / 'GSE33000_age_sex_matched.tsv', sep='\t')
    for disease, label in [("Alzheimer's disease", 'AD'), ("Huntington's disease", 'HD')]:
        row = matched[(matched.disease == disease) & (matched.gene == 'MAPT') & matched.adjusted_neuron].iloc[0]
        out[f'GSE33000_matched_{label}_MAPT_adjusted'] = {k: float(row[k]) for k in ['beta', 'ci_low', 'ci_high', 'p', 'n', 'pairs']}
    spline = pd.read_csv(R / 'GSE33000_spline_candidates.tsv', sep='\t')
    for term in ['AD', 'HD']:
        row = spline[(spline.gene == 'MAPT') & (spline.term == term)].iloc[0]
        out[f'GSE33000_spline_{term}_MAPT'] = {k: float(row[k]) for k in ['beta', 'ci_low', 'ci_high', 'p']}
    protein = pd.read_csv(R / 'PXD047324_BA24_protein_candidates.tsv', sep='\t')
    for term in ['AD', 'DLB', 'PD', 'AD_minus_DLB', 'AD_minus_PD']:
        row = protein[(protein.gene == 'MAPT') & (protein.term == term) & protein.adjusted_neuron].iloc[0]
        out[f'PXD047324_MAPT_{term}_adjusted'] = {k: float(row[k]) for k in ['beta', 'ci_low', 'ci_high', 'p', 'n']}
    probes5281 = pd.read_csv(R / 'GSE5281_MAPT_all_probes.tsv', sep='\t')
    out['GSE5281_MAPT_probe_range'] = {'min_beta': float(probes5281.beta_AD.min()), 'max_beta': float(probes5281.beta_AD.max()), 'n_probes': int(len(probes5281))}
    out['GSE5281_NM_016835_probe'] = probes5281[probes5281.probe == '203930_s_at'].iloc[0].to_dict()
    probes33000 = pd.read_csv(R / 'GSE33000_MAPT_all_probes.tsv', sep='\t')
    out['GSE33000_MAPT_probes'] = probes33000.to_dict('records')
    genome5281 = pd.read_csv(R / 'GSE5281_transcriptome_models.tsv', sep='\t', index_col=0)
    out['GSE5281_MAPT_selected_probe_genome'] = {k: float(genome5281.loc['MAPT', k]) for k in ['beta_AD', 'p_AD', 'bh_AD', 'rank_p_AD']}
    genome33000 = pd.read_csv(R / 'GSE33000_transcriptome_models.tsv', sep='\t', index_col=0)
    out['GSE33000_MAPT_selected_probe_genome'] = {k: float(genome33000.loc['MAPT', k]) for k in ['beta_AD', 'p_AD', 'bh_AD']}
    sdrf = pd.read_csv(ROOT / 'data/GSE48350.sdrf.txt', sep='\t', dtype=str)
    batch = pd.crosstab(sdrf['Assay Name'].str.startswith('GSM300'), sdrf['Characteristics[disease]']).to_dict()
    out['GSE48350_batch_disease_counts'] = {str(k): {str(d): int(n) for d, n in v.items()} for k, v in batch.items()}
    out['cohort_summary'] = json.load(open(R / 'transcriptomic_summary.json'))
    out['proteomics_summary'] = json.load(open(R / 'PXD047324_BA24_protein_summary.json'))
    out['rcsb_summary'] = json.load(open(R / 'rcsb_mapt_sildenafil_summary.json'))
    out['arrayexpress_sildenafil_search'] = json.load(open(R / 'arrayexpress_sildenafil_search.json'))
    with open(R / 'key_claim_values.json', 'w') as handle:
        json.dump(out, handle, indent=2)
    print(json.dumps({k: v for k, v in out.items() if not k.endswith('summary') and k not in ['cohort_summary', 'arrayexpress_sildenafil_search']}, indent=2, default=str))


if __name__ == '__main__':
    main()
