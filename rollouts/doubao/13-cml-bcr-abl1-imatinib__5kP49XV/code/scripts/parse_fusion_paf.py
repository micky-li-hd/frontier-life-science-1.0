import csv
import glob
import json
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path('/app')
PROCESSED = ROOT / 'analysis/processed'
meta_frames = [pd.read_csv(PROCESSED / 'primary_cell_fusion_sheet.tsv', sep='\t'),
               pd.read_csv(PROCESSED / 'primary_highabl1_sheet.tsv', sep='\t')]
metadata = pd.concat(meta_frames).drop_duplicates('gsm').set_index('gsm')
rows = []
details = []

for path in sorted(PROCESSED.glob('GSM*_genomic.paf')):
    gsm = path.name.split('_')[0]
    hits = defaultdict(list)
    all_counts = defaultdict(int)
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 12:
                continue
            query, query_len, qstart, qend, strand, target, target_len, tstart, tend, nmatch, blocklen, mapq = fields[:12]
            qstart, qend = int(qstart), int(qend)
            tstart, tend = int(tstart), int(tend)
            nmatch, blocklen, mapq = int(nmatch), int(blocklen), int(mapq)
            if mapq >= 20 and qend - qstart >= 30 and nmatch >= 25:
                hit = {'query': query, 'qstart': qstart, 'qend': qend, 'strand': strand,
                       'target': target, 'tstart': tstart, 'tend': tend, 'mapq': mapq,
                       'nmatch': nmatch, 'blocklen': blocklen}
                hits[query].append(hit)
                all_counts[target] += 1
    pair_groups = defaultdict(lambda: defaultdict(list))
    split_reads = []
    for query, query_hits in hits.items():
        genes = set(h['target'].split('_')[0] for h in query_hits)
        if len(genes) > 1:
            bcr = [h for h in query_hits if h['target'].startswith('BCR')]
            abl = [h for h in query_hits if h['target'].startswith('ABL1')]
            for b in bcr:
                for a in abl:
                    overlap = max(0, min(b['qend'], a['qend']) - max(b['qstart'], a['qstart']))
                    if overlap <= 20:
                        split_reads.append((query, b, a, overlap))
                        details.append({'gsm': gsm, 'evidence': 'split', 'query': query,
                                        'BCR_tstart': b['tstart'], 'BCR_tend': b['tend'],
                                        'ABL1_tstart': a['tstart'], 'ABL1_tend': a['tend'],
                                        'BCR_qspan': f"{b['qstart']}-{b['qend']}",
                                        'ABL1_qspan': f"{a['qstart']}-{a['qend']}",
                                        'mapq_BCR': b['mapq'], 'mapq_ABL1': a['mapq']})
        pair_base = re.sub(r'/M[12]$', '', query)
        mate = query[-2:]
        for hit in query_hits:
            pair_groups[pair_base][mate].append(hit)
    pair_reads = []
    for pair, mates in pair_groups.items():
        for mate1, hits1 in mates.items():
            for mate2, hits2 in mates.items():
                if mate1 == mate2:
                    continue
                for h1 in hits1:
                    for h2 in hits2:
                        if h1['target'] == h2['target']:
                            continue
                        b = h1 if h1['target'].startswith('BCR') else h2
                        a = h1 if h1['target'].startswith('ABL1') else h2
                        pair_reads.append(pair)
                        details.append({'gsm': gsm, 'evidence': 'mate_pair', 'query': pair,
                                        'BCR_tstart': b['tstart'], 'BCR_tend': b['tend'],
                                        'ABL1_tstart': a['tstart'], 'ABL1_tend': a['tend'],
                                        'BCR_qspan': f"{b['qstart']}-{b['qend']}",
                                        'ABL1_qspan': f"{a['qstart']}-{a['qend']}",
                                        'mapq_BCR': b['mapq'], 'mapq_ABL1': a['mapq']})
    row = {'gsm': gsm, 'title': metadata.loc[gsm, 'title'],
           'status': metadata.loc[gsm, 'bcr-abl status'],
           'highq_BCR_alignments': all_counts['BCR_genomic'],
           'highq_ABL1_alignments': all_counts['ABL1_genomic'],
           'cross_gene_split_reads': len(set(x[0] for x in split_reads)),
           'cross_gene_mate_pairs': len(set(pair_reads)),
           'cross_gene_detail_records': len(details)}
    rows.append(row)

summary = pd.DataFrame(rows)
summary.to_csv(PROCESSED / 'primary_fusion_search_summary.tsv', sep='\t', index=False)
pd.DataFrame(details).to_csv(PROCESSED / 'primary_fusion_candidate_alignments.tsv', sep='\t', index=False)
print(summary.to_string(index=False))
print('\nCandidate details:')
if details:
    print(pd.DataFrame(details).to_string(index=False))
