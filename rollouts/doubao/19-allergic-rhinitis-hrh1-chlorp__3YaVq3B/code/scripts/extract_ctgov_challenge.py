#!/usr/bin/env python3
import json
from pathlib import Path
import pandas as pd

root = Path('/app')
d = json.loads((root/'analysis/raw/ctgov_NCT02402465.json').read_text())
proto = d['protocolSection']
res = d['resultsSection']
groups = {}
for om0 in res['outcomeMeasuresModule']['outcomeMeasures']:
    for g in om0.get('groups', []):
        groups[g['id']] = g['title']
rows = []
analyses = []
wanted = ['Sneezes After Allergen Challenge', 'Total Nasal Symptom Score',
          'Change From Baseline Response in Albumin Levels in Nasal Lavage Following Each Challenge',
          'Histamine', 'Tryptase']
for om in res['outcomeMeasuresModule']['outcomeMeasures']:
    if om['title'] not in wanted:
        continue
    for ai, analysis in enumerate(om.get('analyses', [])):
        analyses.append({'outcome': om['title'], 'analysis_index': ai, **analysis})
    for ci, cls in enumerate(om.get('classes', [])):
        period = cls.get('title') or 'aggregate'
        for cat in cls.get('categories', []):
            category = cat.get('title')
            for m in cat.get('measurements', []):
                rows.append({
                    'outcome': om['title'], 'period': period, 'category': category,
                    'group_id': m.get('groupId'), 'group': groups.get(m.get('groupId')),
                    'mean_or_median': m.get('value'), 'spread': m.get('spread'),
                    'lowerLimit': m.get('lowerLimit'), 'upperLimit': m.get('upperLimit'),
                    'paramType': om.get('paramType'), 'dispersionType': om.get('dispersionType'),
                    'unitOfMeasure': om.get('unitOfMeasure'),
                })
out = pd.DataFrame(rows)
out.to_csv(root/'analysis/processed/ctgov_NCT02402465_outcomes.tsv', sep='\t', index=False)
a = pd.DataFrame(analyses)
a.to_csv(root/'analysis/processed/ctgov_NCT02402465_analyses.tsv', sep='\t', index=False)
summary = {
    'nct': proto['identificationModule']['nctId'],
    'title': proto['identificationModule']['briefTitle'],
    'allocation': proto['designModule']['designInfo']['allocation'],
    'intervention_model': proto['designModule']['designInfo']['interventionModel'],
    'masking': proto['designModule']['designInfo']['maskingInfo'],
    'enrollment': proto['designModule']['enrollmentInfo'],
    'groups': groups,
    'outcome_descriptions': {o['measure']: o.get('description') for o in proto['outcomesModule']['primaryOutcomes'] + proto['outcomesModule']['secondaryOutcomes'] + proto['outcomesModule'].get('otherOutcomes', []) if o['measure'] in wanted},
    'posted_analyses': analyses,
}
(root/'analysis/processed/ctgov_NCT02402465_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
print('enrollment', summary['enrollment'])
print('groups', groups)
for outcome in wanted:
    print('\n###', outcome)
    print(out[out.outcome.eq(outcome)][['period','group','mean_or_median','spread','unitOfMeasure']].to_string(index=False))
    print('analyses:')
    for x in analyses:
        if x['outcome'] == outcome:
            print({k:v for k,v in x.items() if k not in ['outcome','analysis_index']})
