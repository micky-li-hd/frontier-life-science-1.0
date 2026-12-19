import json
import math
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

root = Path(__file__).resolve().parents[2]
variants = pd.read_csv(root / 'analysis/tables/hae_cohort_variant_counts.tsv', sep='\t')
row = variants.loc[variants.rsid == 'rs3733402'].iloc[0]
assert int(row.called_alleles) == 466
assert int(row.alt_alleles) == 259

ensembl = json.loads((root / 'data/raw/ensembl_rs3733402.json').read_text())
populations = {}
for entry in ensembl['populations']:
    if entry['population'] in {'gnomADe:nfe', 'gnomADe:ALL'}:
        populations.setdefault(entry['population'], {})[entry['allele']] = entry

records = []
for population in ['gnomADe:nfe', 'gnomADe:ALL']:
    alleles = populations[population]
    control_a = int(alleles['A']['allele_count'])
    control_g = int(alleles['G']['allele_count'])
    case_a = int(row.alt_alleles)
    case_g = int(row.called_alleles - row.alt_alleles)
    table = [[case_a, case_g], [control_a, control_g]]
    odds_ratio, p_value = fisher_exact(table, alternative='two-sided')
    standard_error = math.sqrt(1 / case_a + 1 / case_g + 1 / control_a + 1 / control_g)
    ci_low = math.exp(math.log(odds_ratio) - 1.959963984540054 * standard_error)
    ci_high = math.exp(math.log(odds_ratio) + 1.959963984540054 * standard_error)
    records.append({
        'population': population,
        'case_A': case_a,
        'case_G': case_g,
        'control_A': control_a,
        'control_G': control_g,
        'control_A_frequency': control_a / (control_a + control_g),
        'odds_ratio': odds_ratio,
        'woolf_ci95_low': ci_low,
        'woolf_ci95_high': ci_high,
        'fisher_two_sided_p': p_value,
        'n_variant_rows_bonferroni': len(variants),
        'bonferroni_p_across_18_rows': min(1.0, p_value * len(variants)),
    })

out = pd.DataFrame(records)
out.to_csv(root / 'analysis/tables/klkb1_rs3733402_external_comparison.tsv', sep='\t', index=False)
print(out.to_string(index=False))
