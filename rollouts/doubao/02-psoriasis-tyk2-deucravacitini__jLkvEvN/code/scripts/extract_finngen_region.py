#!/usr/bin/env python3
import csv
import pysam

URL = 'https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_L12_PSORIASIS.gz'
HEADER = ['chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls']
start, end = 9_850_000, 10_881_000
out = '/app/analysis/data/finngen_R10_psoriasis_TYK2_region.tsv'
tbx = pysam.TabixFile(URL)
count = 0
with open(out, 'w', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(HEADER)
    for line in tbx.fetch('19', start, end):
        writer.writerow(line.split('\t'))
        count += 1
print('rows', count, 'region', f'19:{start}-{end}', 'output', out)
