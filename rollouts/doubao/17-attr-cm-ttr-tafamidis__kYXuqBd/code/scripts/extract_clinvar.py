#!/usr/bin/env python3
"""Extract TTR ClinVar records from the indexed GRCh38 VCF."""
import csv
import json
from pathlib import Path

import pysam

ROOT = Path('/app/analysis')
RAW = ROOT / 'raw'
OUT = ROOT / 'processed'
OUT.mkdir(exist_ok=True)
URL = 'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz'
GENE_START = 31557008
GENE_END = 31606585


def scalar(value):
    if isinstance(value, tuple):
        return '|'.join(str(x) for x in value)
    return value


raw_records = []
variant_rows = []
with pysam.VariantFile(URL) as vcf:
    for rec in vcf.fetch('18', GENE_START, GENE_END):
        geneinfo = scalar(rec.info.get('GENEINFO', ''))
        if 'TTR:7276' not in geneinfo:
            continue
        info = {key: scalar(value) for key, value in rec.info.items()}
        raw_records.append({
            'chrom': rec.chrom,
            'pos': rec.pos,
            'id': rec.id,
            'ref': rec.ref,
            'alts': list(rec.alts or []),
            'qual': rec.qual,
            'filter': list(rec.filter.keys()),
            'info': info,
        })
        alts = list(rec.alts or [])
        for alt_index, alt in enumerate(alts):
            row = {
                'chrom': rec.chrom,
                'pos': rec.pos,
                'vcf_id': rec.id,
                'ref': rec.ref,
                'alt': alt,
            }
            for key in [
                'ALLELEID', 'CLNDN', 'CLNDISDB', 'CLNHGVS', 'CLNREVSTAT',
                'CLNSIG', 'CLNSIGCONF', 'CLNSIGSCV', 'CLNVC', 'GENEINFO',
                'MC', 'ORIGIN', 'RS', 'AF_EXAC', 'AF_TGP', 'AF_ESP',
            ]:
                value = rec.info.get(key, '')
                if isinstance(value, tuple) and len(value) == len(alts):
                    value = value[alt_index]
                row[key] = scalar(value)
            variant_rows.append(row)

(RAW / 'clinvar_TTR_records.json').write_text(json.dumps(raw_records, indent=1))
fields = sorted({key for row in variant_rows for key in row})
with (OUT / 'clinvar_TTR_variants.tsv').open('w', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
    writer.writeheader()
    writer.writerows(variant_rows)

summary = {
    'source': URL,
    'region_GRCh38': ['18', GENE_START, GENE_END],
    'vcf_records': len(raw_records),
    'allele_rows': len(variant_rows),
    'unique_allele_ids': len({row['ALLELEID'] for row in variant_rows}),
}
(OUT / 'clinvar_extract_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
