#!/usr/bin/env python3
"""Join ClinVar GRCh38 aggregate records, protein names and gnomAD counts."""
import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path('/app/analysis')
RAW = ROOT / 'raw'
OUT = ROOT / 'processed'
SUMMARY_GZ = RAW / 'clinvar_variant_summary.txt.gz'
VCF_TABLE = OUT / 'clinvar_TTR_variants.tsv'
GNOMAD = RAW / 'gnomad_TTR_variants_response.json'

cache_path = OUT / 'clinvar_variant_summary_TTR_GRCh38.tsv'
records = {}
if cache_path.exists():
    with cache_path.open(newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            records[row['#AlleleID']] = row
else:
    with gzip.open(SUMMARY_GZ, 'rt', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames
        for row in reader:
            if row['GeneSymbol'] != 'TTR' or row['Assembly'] != 'GRCh38':
                continue
            allele_id = row['#AlleleID']
            if allele_id in records:
                old = records[allele_id]
                if int(row['NumberSubmitters'] or 0) <= int(old['NumberSubmitters'] or 0):
                    continue
            records[allele_id] = row
    with cache_path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(records.values())

vcf = pd.read_csv(VCF_TABLE, sep='\t', dtype=str).fillna('')
rows = []
for row in vcf.to_dict('records'):
    ann = records.get(row['ALLELEID'], {})
    name = ann.get('Name', '')
    protein_match = re.search(r'\(p\.([^)]+)\)', name)
    c_match = re.search(r':(c\.[^ ]+)', name)
    protein = protein_match.group(1) if protein_match else ''
    cdna = c_match.group(1) if c_match else ''
    residue_match = re.fullmatch(r'([A-Za-z]{3})(\d+)([A-Za-z]{3}|=)', protein)
    precursor_pos = int(residue_match.group(2)) if residue_match else np.nan
    mature_pos = precursor_pos - 20 if np.isfinite(precursor_pos) and 21 <= precursor_pos <= 147 else np.nan
    row.update({
        'name': name,
        'c_hgvs': cdna,
        'protein_change': protein,
        'precursor_residue': precursor_pos,
        'mature_residue': mature_pos,
        'phenotype_list': ann.get('PhenotypeList', ''),
        'review_status': ann.get('ReviewStatus', row.get('CLNREVSTAT', '')),
        'number_submitters': int(ann.get('NumberSubmitters') or 0),
        'last_evaluated': ann.get('LastEvaluated', ''),
        'variation_id': ann.get('VariationID', ''),
        'clin_sig_simple': ann.get('ClinSigSimple', ''),
    })
    rows.append(row)

df = pd.DataFrame(rows)
df['variant_id'] = '18-' + df.pos + '-' + df.ref + '-' + df.alt

gnomad_rows = json.loads(GNOMAD.read_text())['data']['gene']['variants']
gnomad = {}
for item in gnomad_rows:
    exome = item.get('exome') or {}
    genome = item.get('genome') or {}
    ac = int(exome.get('ac') or 0) + int(genome.get('ac') or 0)
    an = int(exome.get('an') or 0) + int(genome.get('an') or 0)
    ac_hom = int(exome.get('ac_hom') or 0) + int(genome.get('ac_hom') or 0)
    gnomad[item['variant_id']] = {
        'gnomad_ac': ac,
        'gnomad_an': an,
        'gnomad_af': ac / an if an else np.nan,
        'gnomad_ac_hom': ac_hom,
        'gnomad_exome_ac': exome.get('ac'),
        'gnomad_exome_an': exome.get('an'),
        'gnomad_genome_ac': genome.get('ac'),
        'gnomad_genome_an': genome.get('an'),
    }
for field in ['gnomad_ac', 'gnomad_an', 'gnomad_af', 'gnomad_ac_hom']:
    df[field] = df.variant_id.map(lambda vid: gnomad.get(vid, {}).get(field, np.nan))
df['in_gnomad_response'] = df.variant_id.isin(gnomad)

def classify(value):
    if value in {'Pathogenic', 'Likely_pathogenic', 'Pathogenic/Likely_pathogenic'}:
        return 'P/LP'
    if value in {'Benign', 'Likely_benign', 'Benign/Likely_benign'}:
        return 'B/LB'
    if value == 'Uncertain_significance':
        return 'VUS'
    if value == 'Conflicting_classifications_of_pathogenicity':
        return 'conflicting'
    return 'other'

df['class_group'] = df.CLNSIG.map(classify)
df['is_missense'] = df.MC.str.contains('missense_variant', regex=False)
df['phenotype_amyloid'] = df.phenotype_list.str.contains('amyloid', case=False, regex=False)
df['phenotype_cardiomyopathy'] = df.phenotype_list.str.contains('cardiomyopathy', case=False, regex=False)
df['expert_or_multi_no_conflict'] = df.review_status.str.contains(
    'expert panel|practice guideline|multiple submitters, no conflicts', case=False, regex=True
)

df.to_csv(OUT / 'clinvar_TTR_annotated.tsv', sep='\t', index=False)
plp = df[df.class_group == 'P/LP'].sort_values(['number_submitters', 'pos'], ascending=[False, True])
plp.to_csv(OUT / 'clinvar_TTR_PLP.tsv', sep='\t', index=False)

summary = {
    'clinvar_GRCh38_TTR_alleles_in_vcf': int(len(df)),
    'variant_summary_GRCh38_alleles_matched': int(df.name.ne('').sum()),
    'class_counts': {key: int(value) for key, value in df.class_group.value_counts().items()},
    'missense_counts_by_class': {
        key: int(value) for key, value in df[df.is_missense].class_group.value_counts().items()
    },
    'PLP': {
        'n': int(len(plp)),
        'missense': int(plp.is_missense.sum()),
        'amyloid_phenotype_list': int(plp.phenotype_amyloid.sum()),
        'cardiomyopathy_phenotype_list': int(plp.phenotype_cardiomyopathy.sum()),
        'expert_or_multiple_no_conflict': int(plp.expert_or_multi_no_conflict.sum()),
        'number_submitters_median': float(plp.number_submitters.median()),
        'number_submitters_max': int(plp.number_submitters.max()),
        'mature_residue_range_missense': [
            float(plp.loc[plp.is_missense, 'mature_residue'].min()),
            float(plp.loc[plp.is_missense, 'mature_residue'].max()),
        ],
    },
    'gnomad': {
        'variants_in_gene_response': len(gnomad),
        'clinvar_alleles_matched': int(df.in_gnomad_response.sum()),
        'PLP_matched': int(plp.in_gnomad_response.sum()),
        'BLB_matched': int(df.loc[df.class_group == 'B/LB', 'in_gnomad_response'].sum()),
    },
}

for group in ['P/LP', 'B/LB']:
    subset = df[(df.class_group == group) & df.in_gnomad_response]
    af = subset.gnomad_af.dropna()
    summary[f'{group}_gnomad'] = {
        'n': int(len(af)),
        'median_af': float(af.median()),
        'max_af': float(af.max()),
        'n_af_lt_1e-4': int((af < 1e-4).sum()),
        'fraction_af_lt_1e-4': float((af < 1e-4).mean()),
        'n_ac_zero': int((subset.gnomad_ac == 0).sum()),
    }

plp_af = df.loc[(df.class_group == 'P/LP') & df.in_gnomad_response, 'gnomad_af'].dropna()
blb_af = df.loc[(df.class_group == 'B/LB') & df.in_gnomad_response, 'gnomad_af'].dropna()
summary['AF_mannwhitney_PLP_vs_BLB'] = {
    'U': float(stats.mannwhitneyu(plp_af, blb_af, alternative='two-sided').statistic),
    'p': float(stats.mannwhitneyu(plp_af, blb_af, alternative='two-sided').pvalue),
}
contingency = [
    [int((plp_af < 1e-4).sum()), int((plp_af >= 1e-4).sum())],
    [int((blb_af < 1e-4).sum()), int((blb_af >= 1e-4).sum())],
]
summary['AF_lt_1e-4_fisher_PLP_vs_BLB'] = {
    'table': contingency,
    'odds_ratio': float(stats.fisher_exact(contingency).statistic),
    'p': float(stats.fisher_exact(contingency).pvalue),
}

examples = {}
for label, pattern in [('V30M_mature_V50M_precursor', r'Val50Met'), ('V122I_mature_V142I_precursor', r'Val142Ile')]:
    match = df[df.protein_change.str.fullmatch(pattern)]
    # fullmatch pattern above is intentionally simple; fall back to substring if needed.
    if match.empty:
        match = df[df.protein_change.str.contains(pattern, regex=True)]
    examples[label] = match[[
        'pos', 'ref', 'alt', 'ALLELEID', 'protein_change', 'mature_residue',
        'CLNSIG', 'review_status', 'number_submitters', 'phenotype_list',
        'gnomad_ac', 'gnomad_an', 'gnomad_af',
    ]].to_dict('records')
summary['examples'] = examples

summary['top_PLP_by_submitters'] = plp.head(20)[[
    'protein_change', 'mature_residue', 'CLNSIG', 'review_status',
    'number_submitters', 'phenotype_cardiomyopathy', 'gnomad_af',
]].to_dict('records')

(OUT / 'clinvar_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
