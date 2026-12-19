#!/usr/bin/env python3
"""Recalculate CFTR F312del observations from raw cells in the supplied XLSX.

Only literal numeric observation cells are read. Formula cells and narrative
statistics are deliberately not used.
"""
from __future__ import annotations

import hashlib
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy import stats
from statsmodels.stats.oneway import anova_oneway

ROOT = Path('/app')
XLSX = ROOT / 'analysis/raw/jci.insight.148841.sdd1.xlsx'
OUT = ROOT / 'analysis/results.json'
wb = load_workbook(XLSX, data_only=False, read_only=True)


def values(sheet: str, row: int, columns: str) -> list[float]:
    ws = wb[sheet]
    ans = []
    for col in columns:
        cell = ws[f'{col}{row}']
        if cell.value is None:
            continue
        assert not (isinstance(cell.value, str) and cell.value.startswith('=')), cell.coordinate
        ans.append(float(cell.value))
    return ans


def summary(x: list[float]) -> dict:
    a = np.asarray(x, dtype=float)
    n = len(a)
    mean = float(a.mean())
    sd = float(a.std(ddof=1)) if n > 1 else None
    sem = sd / math.sqrt(n) if sd is not None else None
    if n > 1:
        crit = stats.t.ppf(0.975, n - 1)
        ci = [mean - crit * sem, mean + crit * sem]
    else:
        ci = None
    return {'n': n, 'values': [float(v) for v in a], 'mean': mean,
            'sd': sd, 'sem': sem, 'ci95_mean': ci}


def welch_compare(a: list[float], b: list[float], label_a: str, label_b: str) -> dict:
    """Compare a minus b with Welch CI and two-sided p-value."""
    av, bv = np.asarray(a), np.asarray(b)
    na, nb = len(av), len(bv)
    va, vb = av.var(ddof=1), bv.var(ddof=1)
    diff = float(av.mean() - bv.mean())
    se2 = va / na + vb / nb
    se = math.sqrt(se2)
    df = se2 ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    crit = stats.t.ppf(0.975, df)
    res = stats.ttest_ind(av, bv, equal_var=False)
    student = stats.ttest_ind(av, bv, equal_var=True)
    return {
        'comparison': f'{label_a} minus {label_b}',
        'difference': diff, 'se': se, 'df': float(df),
        'ci95_difference': [diff - crit * se, diff + crit * se],
        'welch_p': float(res.pvalue),
        'student_p': float(student.pvalue),
    }


def exact_permutation_mean_p(a: list[float], b: list[float]) -> dict:
    """Exact two-sided permutation p for difference in means, exhaustive assignments."""
    av, bv = np.asarray(a), np.asarray(b)
    combined = np.concatenate([av, bv])
    n = len(av)
    observed = abs(float(av.mean() - bv.mean()))
    count = 0
    total = 0
    for idx in combinations(range(len(combined)), n):
        mask = np.zeros(len(combined), dtype=bool)
        mask[list(idx)] = True
        diff = abs(float(combined[mask].mean() - combined[~mask].mean()))
        if diff >= observed - 1e-12:
            count += 1
        total += 1
    return {'p': count / total, 'extreme_assignments': count, 'assignments': total}


def anova(groups: list[list[float]]) -> dict:
    standard = stats.f_oneway(*groups)
    try:
        welch_result = anova_oneway(groups, use_var='unequal', welch_correction=True)
        welch_dict = {'F': float(welch_result.statistic), 'p': float(welch_result.pvalue),
                      'df': [float(x) for x in welch_result.df]}
    except Exception as exc:
        welch_dict = {'error': repr(exc)}
    return {'standard_F': float(standard.statistic), 'standard_p': float(standard.pvalue),
            'welch': welch_dict}


def holm(pvalues: list[float]) -> list[float]:
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: pvalues[i])
    adjusted = [None] * m
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * pvalues[i])
        adjusted[i] = min(1.0, running)
    return adjusted


results = {
    'source': {
        'path': str(XLSX),
        'sha256': hashlib.sha256(XLSX.read_bytes()).hexdigest(),
        'reading_rule': 'literal numeric cells only; formulas and narrative statistics ignored',
    },
    'participant_isc': {},
    'single_channel': {},
    'vx770': {},
    'maturation_heK293': {},
    'maturation_cfbe': {},
    'cfbe_isc': {},
    'excluded_sheets': {
        'Source Data for Figure 7': 'Only group means/SEM/n and precomputed curve fits; no replicate-level observations. Not used.'
    },
}

# Figure 2: one value per individual; each is a mean of four technical replicates.
p2_sheet = 'Source Data for Figure 2'
p2 = {
    'F312del/F508del': values(p2_sheet, 0, '') if False else values(p2_sheet, 7, 'B') + values(p2_sheet, 8, 'B') + values(p2_sheet, 9, 'B'),
    'F508del/WT': values(p2_sheet, 7, 'D') + values(p2_sheet, 8, 'D') + values(p2_sheet, 9, 'D'),
    'WT/WT': values(p2_sheet, 7, 'F') + values(p2_sheet, 8, 'F') + values(p2_sheet, 9, 'F') + values(p2_sheet, 10, 'F') + values(p2_sheet, 11, 'F') + values(p2_sheet, 12, 'F') + values(p2_sheet, 13, 'F') + values(p2_sheet, 14, 'F') + values(p2_sheet, 15, 'F') + values(p2_sheet, 16, 'F') + values(p2_sheet, 17, 'F') + values(p2_sheet, 18, 'F'),
}
results['participant_isc']['observation_unit'] = 'individual; workbook says each individual value is mean of 4 technical replicates; sheet unit uA'
results['participant_isc']['groups'] = {k: summary(v) for k, v in p2.items()}
results['participant_isc']['anova'] = anova(list(p2.values()))
for a, b in [('F312del/F508del', 'F508del/WT'), ('F312del/F508del', 'WT/WT'), ('F508del/WT', 'WT/WT')]:
    cmp = welch_compare(p2[a], p2[b], a, b)
    cmp['exact_permutation'] = exact_permutation_mean_p(p2[a], p2[b])
    results['participant_isc'].setdefault('comparisons', []).append(cmp)

# Figure 4: B:I are replicate columns; F312del has only five observations for MBD/IBI.
s4 = 'Source Data for Figure 4'
fig4_specs = [
    ('current_amplitude_magnitude', 6, 7, list('BCDEFGHI'), True, 'recorded negative current values multiplied by -1; original sheet gives no current unit'),
    ('open_probability_Po', 15, 16, list('BCDEFGHI'), False, 'dimensionless'),
    ('MBD', 24, 25, list('BCDEFGHI'), False, 'sheet does not state duration unit'),
    ('IBI', 33, 34, list('BCDEFGHI'), False, 'sheet does not state duration unit'),
]
welch_ps = []
for name, wtrow, mutrow, cols, negate, unit_note in fig4_specs:
    wt = values(s4, wtrow, ''.join(cols))
    mut = values(s4, mutrow, ''.join(cols))
    if negate:
        wt, mut = [-x for x in wt], [-x for x in mut]
    cmp = welch_compare(mut, wt, 'F312del', 'WT')
    cmp['exact_permutation'] = exact_permutation_mean_p(mut, wt)
    ratio = float(np.mean(mut) / np.mean(wt))
    rec = {'observation_unit': 'listed replicate recording; independence (cell/patch) not documented',
           'unit_note': unit_note, 'WT': summary(wt), 'F312del': summary(mut),
           'F312del_over_WT_mean_ratio': ratio, 'percent_difference': 100 * (ratio - 1),
           'comparison': cmp}
    if len(wt) == len(mut):
        paired = stats.ttest_rel(mut, wt)
        rec['columnwise_paired_sensitivity'] = {
            'n_pairs': len(wt),
            'F312del_minus_WT_mean': float(np.mean(np.asarray(mut) - np.asarray(wt))),
            'F312del_lower_in_columns': int(sum(np.asarray(mut) < np.asarray(wt))),
            'paired_t_p': float(paired.pvalue),
            'note': 'Pairing by column number is not documented; sensitivity only.',
        }
    results['single_channel'][name] = rec
    welch_ps.append(cmp['welch_p'])
for name, adj in zip([x[0] for x in fig4_specs], holm(welch_ps)):
    results['single_channel'][name]['comparison']['holm_p_across_4_endpoints'] = adj

# Figure 5: dose rows, B:I, blanks omitted. Analyze current magnitude and Po.
s5 = 'Source Data for Figure 5'
dose_rows = [('control', 6, 18), ('10 nM VX-770', 7, 19), ('100 nM VX-770', 8, 20),
             ('1 uM VX-770', 9, 21), ('10 uM VX-770', 10, 22)]
for endpoint, control_row, row_offset, negate in [
    ('current_amplitude_magnitude', 6, 0, True),
    ('open_probability_Po', 18, 0, False),
]:
    groups = {}
    for label, current_row, po_row in dose_rows:
        row = current_row if endpoint.startswith('current') else po_row
        vals = values(s5, row, 'BCDEFGHI')
        groups[label] = [-v for v in vals] if negate else vals
    control = groups['control']
    rec = {'observation_unit': 'listed replicate recording; independence not documented',
           'groups': {k: summary(v) for k, v in groups.items()},
           'anova_all_5_groups': anova(list(groups.values())),
           'comparisons_vs_control': []}
    ps = []
    labels = [k for k in groups if k != 'control']
    for label in labels:
        cmp = welch_compare(groups[label], control, label, 'control')
        rec['comparisons_vs_control'].append(cmp)
        ps.append(cmp['welch_p'])
    for cmp, adj in zip(rec['comparisons_vs_control'], holm(ps)):
        cmp['holm_p_across_4_doses'] = adj
    # Dunnett is a model-based, family-wise comparison appropriate for all doses vs one control.
    try:
        dun = stats.dunnett(*[groups[k] for k in labels], control=control,
                            alternative='two-sided', random_state=20261217)
        ci = dun.confidence_interval(confidence_level=0.95)
        rec['dunnett_vs_control'] = {
            'pvalues': [float(x) for x in dun.pvalue],
            'statistic': [float(x) for x in dun.statistic],
            'ci95_low': [float(x) for x in ci.low],
            'ci95_high': [float(x) for x in ci.high],
            'labels': labels,
        }
    except Exception as exc:
        rec['dunnett_vs_control'] = {'error': repr(exc)}
    results['vx770'][endpoint] = rec

# Figure 6A maturation fractions.
s6a = 'Source Data for Figure 6A'
for platform, rows in [
    ('HEK293_transient', {'F312del': 6, 'F508del': 7, 'WT': 8}),
    ('CFBE_stable', {'WT': 21, 'F312del_C1': 22, 'F312del_C2': 23}),
]:
    groups = {k: values(s6a, r, 'BCD') for k, r in rows.items()}
    rec = {'observation_unit': 'listed replicate blot/lysate measurement; sheet n=3',
           'measure': 'BandC/(BandC+BandB), normalized to Na+/K+-ATPase, as labeled',
           'groups': {k: summary(v) for k, v in groups.items()}, 'comparisons': []}
    if platform == 'HEK293_transient':
        for a, b in [('F312del', 'WT'), ('F312del', 'F508del')]:
            rec['comparisons'].append(welch_compare(groups[a], groups[b], a, b))
    else:
        for a in ['F312del_C1', 'F312del_C2']:
            rec['comparisons'].append(welch_compare(groups[a], groups['WT'], a, 'WT'))
    results[f'maturation_{"heK293" if platform == "HEK293_transient" else "cfbe"}'] = rec

# Figure 6B raw Isc observations, deliberately not using precomputed means or %WT.
s6b = 'Source Data for Figure 6B'
isc_ranges = {
    'F312del_C1': list(range(57, 69)),
    'F312del_C2': list(range(70, 74)),
    'F508del_C1': list(range(75, 78)),
    'F508del_C2': list(range(79, 83)),
    'WT_C1': list(range(84, 88)),
}
groups = {}
for label, rows in isc_ranges.items():
    groups[label] = [values(s6b, r, 'C')[0] for r in rows]
results['cfbe_isc'] = {
    'observation_unit': 'listed Isc observation; sheet unit uA/cm2; replicate independence not documented',
    'groups': {k: summary(v) for k, v in groups.items()},
    'note': 'Raw-current ratios to WT_C1 are not expression-corrected. Workbook %WT values require an external mRNA-function standard curve and were not used.',
}
wt_mean = np.mean(groups['WT_C1'])
results['cfbe_isc']['raw_mean_ratio_to_WT_C1_percent'] = {
    k: 100 * float(np.mean(v) / wt_mean) for k, v in groups.items() if k != 'WT_C1'
}
results['cfbe_isc']['F312del_C2_over_C1_raw_mean_fold'] = float(
    np.mean(groups['F312del_C2']) / np.mean(groups['F312del_C1'])
)

OUT.write_text(json.dumps(results, indent=2, allow_nan=False) + '\n')
print(f'wrote {OUT}')

# Compact console tables.
print('\nParticipant Isc (uA):')
for k, v in results['participant_isc']['groups'].items():
    print(f"  {k:16s} n={v['n']:2d} mean={v['mean']:.4f} sd={v['sd']:.4f} CI={v['ci95_mean']}")
print('  ANOVA', results['participant_isc']['anova'])
for c in results['participant_isc']['comparisons'][:2]:
    print(' ', c['comparison'], 'diff', round(c['difference'], 4), 'CI', [round(x, 4) for x in c['ci95_difference']], 'Welch p', c['welch_p'], 'perm p', c['exact_permutation']['p'])

print('\nSingle-channel:')
for name, rec in results['single_channel'].items():
    c = rec['comparison']
    print(f"  {name:30s} WT={rec['WT']['mean']:.6g} F312={rec['F312del']['mean']:.6g} "
          f"diff={c['difference']:.6g} CI={[round(x,6) for x in c['ci95_difference']]} "
          f"ratio={rec['F312del_over_WT_mean_ratio']:.4f} Welch p={c['welch_p']:.6g} "
          f"Holm={c['holm_p_across_4_endpoints']:.6g} perm={c['exact_permutation']['p']:.6g}")

print('\nVX-770:')
for endpoint, rec in results['vx770'].items():
    print(' ', endpoint, 'ANOVA', rec['anova_all_5_groups'])
    print('   means:', {k: round(v['mean'], 6) for k, v in rec['groups'].items()})
    for c in rec['comparisons_vs_control']:
        print(f"   {c['comparison']}: diff={c['difference']:.6g} CI={[round(x,6) for x in c['ci95_difference']]} p={c['welch_p']:.4g} Holm={c['holm_p_across_4_doses']:.4g}")
    print('   Dunnett:', rec.get('dunnett_vs_control'))

print('\nMaturation:')
for key in ['maturation_heK293', 'maturation_cfbe']:
    rec = results[key]
    print(' ', key, {k: round(v['mean'], 6) for k, v in rec['groups'].items()})
    for c in rec['comparisons']:
        print('   ', c['comparison'], 'diff', round(c['difference'], 6), 'CI', [round(x,6) for x in c['ci95_difference']], 'p', c['welch_p'])

print('\nCFBE raw Isc:')
for k, v in results['cfbe_isc']['groups'].items():
    print(f"  {k:12s} n={v['n']:2d} mean={v['mean']:.6f} sd={v['sd']:.6f}")
print('  raw % WT_C1:', results['cfbe_isc']['raw_mean_ratio_to_WT_C1_percent'])
