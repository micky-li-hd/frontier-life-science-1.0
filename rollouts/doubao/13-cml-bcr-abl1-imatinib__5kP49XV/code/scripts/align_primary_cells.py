import os
import subprocess
import pandas as pd

sheets = [pd.read_csv('/app/analysis/processed/primary_cell_fusion_sheet.tsv', sep='\t'),
          pd.read_csv('/app/analysis/processed/primary_highabl1_sheet.tsv', sep='\t')]
rows = pd.concat(sheets).drop_duplicates('gsm')
for _, row in rows.iterrows():
    gsm = row.gsm
    mate1 = f'/app/analysis/raw/primary_ranges/{gsm}_1.m1.fastq.gz'
    mate2 = f'/app/analysis/raw/primary_ranges/{gsm}_2.m2.fastq.gz'
    if not (os.path.exists(mate1) and os.path.exists(mate2)):
        print(gsm, 'missing FASTQ')
        continue
    output_path = f'/app/analysis/processed/{gsm}_tagged.paf'
    log_path = f'/app/analysis/logs/{gsm}_tagged_minimap2.log'
    command = ['/app/analysis/tools/env/bin/minimap2', '-x', 'sr', '-t', '4', '-c',
               '-N', '20', '-p', '0.1', '/app/analysis/raw/BCR_ABL1_reference.fa', mate1, mate2]
    with open(output_path, 'w') as stdout, open(log_path, 'w') as stderr:
        process = subprocess.run(command, stdout=stdout, stderr=stderr)
    count = sum(1 for _ in open(output_path))
    print(gsm, row.title, row['bcr-abl status'], 'return', process.returncode, 'PAF', count, flush=True)
