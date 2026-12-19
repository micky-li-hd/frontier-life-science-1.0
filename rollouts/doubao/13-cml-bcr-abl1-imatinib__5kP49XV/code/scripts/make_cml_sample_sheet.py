import re
import pandas as pd

samples = pd.read_csv('/app/analysis/processed/GSE100026_samples.tsv', sep='\t')
runs = pd.read_csv('/app/analysis/raw/SRP109177_ena_runs.tsv', sep='\t')
samples['experiment_accession'] = samples['sra'].str.extract(r'term=(SRX\d+)')
selected = samples[samples['title'].str.match(r'(CML-CP|Ctrl)')].copy()
selected['group'] = selected['title'].str.extract(r'^(CML-CP|Ctrl)')[0].map({'CML-CP': 'chronic_phase', 'Ctrl': 'healthy'})
selected = selected.merge(runs, on='experiment_accession', how='left', validate='one_to_one')
assert selected['run_accession'].notna().all()
ftp = selected['fastq_ftp'].str.split(';', expand=True)
selected['fastq1_url'] = 'https://' + ftp[0]
selected['fastq2_url'] = 'https://' + ftp[1]
columns = ['gsm', 'title', 'group', 'experiment_accession', 'run_accession', 'read_count', 'fastq1_url', 'fastq2_url']
selected[columns].to_csv('/app/analysis/processed/cml_fusion_sample_sheet.tsv', sep='\t', index=False)
print(selected[columns[:6]].to_string(index=False))
