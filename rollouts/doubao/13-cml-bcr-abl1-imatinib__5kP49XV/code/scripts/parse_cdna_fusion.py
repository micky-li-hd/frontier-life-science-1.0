from collections import defaultdict
from pathlib import Path
import re
import pandas as pd

ROOT = Path('/app')
rows = []
details = []
for path in sorted((ROOT / 'analysis/processed').glob('GSM*_tagged.paf')):
    gsm = path.name.split('_')[0]
    hits = defaultdict(list)
    for line in path.open():
        f = line.rstrip().split('\t')
        if len(f) < 12:
            continue
        qname, qlen, qstart, qend, strand, target, tlen, tstart, tend, nmatch, block, mapq = f[:12]
        qstart, qend, nmatch, mapq = int(qstart), int(qend), int(nmatch), int(mapq)
        if mapq >= 20 and qend - qstart >= 30 and nmatch >= 25:
            hits[qname].append((target, qstart, qend, int(tstart), int(tend), mapq))
    split_queries = set()
    pair_queries = set()
    by_pair = defaultdict(lambda: defaultdict(set))
    for qname, alignments in hits.items():
        genes = {a[0] for a in alignments}
        if 'BCR' in genes and 'ABL1' in genes:
            for b in [a for a in alignments if a[0] == 'BCR']:
                for a in [x for x in alignments if x[0] == 'ABL1']:
                    overlap = max(0, min(b[2], a[2]) - max(b[1], a[1]))
                    if overlap <= 20:
                        split_queries.add(qname)
                        details.append({'gsm': gsm, 'evidence': 'split', 'query': qname,
                                        'BCR_target_start': b[3], 'ABL1_target_start': a[3]})
        pair = re.sub(r'/M[12]$', '', qname)
        mate = qname[-2:]
        for target in genes:
            by_pair[pair][mate].add(target)
    for pair, mates in by_pair.items():
        for mate1, targets1 in mates.items():
            for mate2, targets2 in mates.items():
                if mate1 == mate2:
                    continue
                if ('BCR' in targets1 and 'ABL1' in targets2) or ('ABL1' in targets1 and 'BCR' in targets2):
                    pair_queries.add(pair)
    rows.append({'gsm': gsm, 'highq_queries_with_any_alignment': len(hits),
                 'cross_gene_split_reads': len(split_queries),
                 'cross_gene_mate_pairs': len(pair_queries)})

summary = pd.DataFrame(rows)
meta = pd.concat([pd.read_csv(ROOT / 'analysis/processed/primary_cell_fusion_sheet.tsv', sep='\t'),
                  pd.read_csv(ROOT / 'analysis/processed/primary_highabl1_sheet.tsv', sep='\t')]).drop_duplicates('gsm')
summary = summary.merge(meta[['gsm', 'title', 'bcr-abl status']], on='gsm', how='left')
summary.to_csv(ROOT / 'analysis/processed/primary_cdna_fusion_summary.tsv', sep='\t', index=False)
pd.DataFrame(details).to_csv(ROOT / 'analysis/processed/primary_cdna_split_candidates.tsv', sep='\t', index=False)
print(summary.to_string(index=False))
print('total split reads', summary.cross_gene_split_reads.sum(), 'total mate pairs', summary.cross_gene_mate_pairs.sum())
