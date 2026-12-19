#!/usr/bin/env python3
import json
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.proportion import confint_proportions_2indep

DATA = Path('/app/data')
OUT = Path('/app/analysis/results')


def noah_analysis():
    data = pd.read_csv(DATA / 'geo/GSE50948_metadata.tsv', sep='\t', dtype=str).fillna('')
    data['pcr_binary'] = (data.pcr == 'pCR').astype(int)
    her2_positive = data[data.arm.isin(['HER2+ CT', 'HER2+ CT H'])].copy()
    her2_positive['H'] = (her2_positive.arm == 'HER2+ CT H').astype(int)
    treated = her2_positive[her2_positive.H == 1]
    control = her2_positive[her2_positive.H == 0]
    table = np.array([[int((treated.pcr == 'pCR').sum()), int((treated.pcr == 'RD').sum())],
                      [int((control.pcr == 'pCR').sum()), int((control.pcr == 'RD').sum())]])
    odds_ratio, fisher_p = stats.fisher_exact(table)
    rd = treated.pcr_binary.mean() - control.pcr_binary.mean()
    rd_ci = confint_proportions_2indep(int(treated.pcr_binary.sum()), len(treated),
                                        int(control.pcr_binary.sum()), len(control),
                                        compare='diff', method='newcomb')
    fit = smf.logit('pcr_binary ~ H', data=her2_positive).fit(disp=0)
    adjusted = smf.logit('pcr_binary ~ H + er + pr', data=her2_positive).fit(disp=0)

    her2_negative = data[data.arm.eq('HER2- CT')]
    ct_positive = data[data.arm.eq('HER2+ CT')]
    negative_table = np.array([[int((her2_negative.pcr == 'pCR').sum()), int((her2_negative.pcr == 'RD').sum())],
                               [int((ct_positive.pcr == 'pCR').sum()), int((ct_positive.pcr == 'RD').sum())]])
    negative_or, negative_fisher_p = stats.fisher_exact(negative_table)

    qpcr = her2_positive.copy()
    qpcr['her2_ct'] = pd.to_numeric(qpcr['her2.ct'], errors='coerce')
    qpcr.loc[qpcr.her2_ct <= 0, 'her2_ct'] = np.nan
    qpcr['negative_ct_z'] = (-qpcr.her2_ct - (-qpcr.her2_ct).mean()) / (-qpcr.her2_ct).std()
    interaction = smf.logit('pcr_binary ~ H * negative_ct_z', data=qpcr).fit(disp=0)
    interaction_adjusted = smf.logit('pcr_binary ~ H * negative_ct_z + er + pr', data=qpcr).fit(disp=0)

    def model_values(model, term):
        return {
            'odds_ratio': float(np.exp(model.params[term])),
            'odds_ratio_95ci': [float(x) for x in np.exp(model.conf_int().loc[term])],
            'p': float(model.pvalues[term]),
            'n': int(model.nobs),
        }

    return {
        'accession': 'GSE50948',
        'design_note': 'HER2+ samples randomized to CT or CT+H; HER2- cohort received CT only.',
        'arms': {arm: {'n': len(group), 'pCR': int(group.pcr_binary.sum()),
                       'RD': int((group.pcr == 'RD').sum()),
                       'pCR_rate': float(group.pcr_binary.mean())}
                 for arm, group in data.groupby('arm')},
        'randomized_her2_positive_comparison': {
            'table_rows_CT_H_then_CT_columns_pCR_RD': table.tolist(),
            'odds_ratio_H_vs_CT': float(odds_ratio),
            'fisher_p': float(fisher_p),
            'risk_difference': float(rd),
            'risk_difference_95ci_newcombe': [float(rd_ci[0]), float(rd_ci[1])],
            'logistic_H': model_values(fit, 'H'),
            'logistic_H_adjusted_ER_PR': model_values(adjusted, 'H'),
        },
        'untreated_with_trastuzumab_her2_negative_context': {
            'HER2_minus_CT_pCR': f"{int(her2_negative.pcr_binary.sum())}/{len(her2_negative)}",
            'HER2_plus_CT_pCR': f"{int(ct_positive.pcr_binary.sum())}/{len(ct_positive)}",
            'odds_ratio_HER2minus_vs_HER2plus_for_pCR_under_CT': float(negative_or),
            'fisher_p': float(negative_fisher_p),
            'limitation': 'No HER2- arm received trastuzumab; this is not a target-negative drug-interaction test.',
        },
        'continuous_her2_qpcr_interaction': {
            'valid_n': int(qpcr.her2_ct.notna().sum()),
            'unadjusted_H_by_negative_ct_z': model_values(interaction, 'H:negative_ct_z'),
            'adjusted_H_by_negative_ct_z': model_values(interaction_adjusted, 'H:negative_ct_z'),
            'interpretation': 'Negative Ct means higher ERBB2 transcript; interaction tests effect heterogeneity within HER2+ tumors, not a HER2-negative control.',
        },
    }


def irsn_analysis():
    data = pd.read_csv(DATA / 'geo/GSE230881_metadata.tsv', sep='\t', dtype=str).fillna('')
    her2 = data[data.her2.eq('Positive')].copy()
    her2['H'] = (her2['anti.her2.therapy'] == 'Trastuzumab').astype(int)
    her2['pcr_binary'] = her2['therapeutic.effect'].eq('pCR (ypT0/N0)').astype(int)
    treated = her2[her2.H == 1]
    control = her2[her2.H == 0]
    table = np.array([[int(treated.pcr_binary.sum()), int((1 - treated.pcr_binary).sum())],
                      [int(control.pcr_binary.sum()), int((1 - control.pcr_binary).sum())]])
    odds_ratio, pvalue = stats.fisher_exact(table)
    return {
        'accession': 'GSE230881',
        'design': 'Observational prospective training/validation cohort; treatment was not randomized in the sample annotation.',
        'HER2_positive_n': len(her2),
        'table_rows_trastuzumab_then_no_trastuzumab_columns_pCR_nonpCR': table.tolist(),
        'trastuzumab_pCR': f"{int(treated.pcr_binary.sum())}/{len(treated)}",
        'no_trastuzumab_pCR': f"{int(control.pcr_binary.sum())}/{len(control)}",
        'odds_ratio': float(odds_ratio),
        'fisher_p': float(pvalue),
    }


def absorbance_analysis():
    root = DATA / 'zenodo4969104/extracted'
    files = [p for p in root.rglob('*Cell Absorbance.xlsx')
             if '__MACOSX' not in p.parts and not p.name.startswith('._')]
    rows = []
    summaries = {}
    for path in files:
        cell = path.parent.name
        ws = openpyxl.load_workbook(path, data_only=True)['Sheet1']
        label_row = None
        for row in ws.iter_rows():
            if row[1].value == 'Blank' and row[2].value == 'Con' and row[3].value == 'Vehicle':
                label_row = row[0].row
                break
        if label_row is None:
            continue
        labels = {ws.cell(label_row, column).value: column
                  for column in range(2, ws.max_column + 1) if ws.cell(label_row, column).value}
        vehicle_values = np.array([ws.cell(label_row + rep, labels['Vehicle']).value
                                   for rep in range(1, 4)], dtype=float)
        conditions = [('Vehicle', 0.0, labels['Vehicle'])]
        for label, column in labels.items():
            if isinstance(label, str) and label.startswith('Tras'):
                conditions.append((label, float(label.replace('Tras', '')), column))
        cell_rows = []
        for label, dose, column in conditions:
            values = np.array([ws.cell(label_row + rep, column).value for rep in range(1, 4)], dtype=float)
            for replicate, value in enumerate(values, 1):
                record = {'cell': cell, 'condition': label, 'dose_label': dose,
                          'replicate': replicate, 'absorbance': float(value),
                          'vehicle_mean_absorbance': float(vehicle_values.mean()),
                          'relative_to_vehicle': float(value / vehicle_values.mean())}
                rows.append(record)
                cell_rows.append(record)
        frame = pd.DataFrame(cell_rows)
        fit = stats.linregress(frame.dose_label, frame.absorbance)
        highest = frame[frame.dose_label == frame.dose_label.max()]
        vehicle = frame[frame.dose_label == 0]
        test = stats.ttest_ind(highest.absorbance, vehicle.absorbance, equal_var=False)
        summaries[cell] = {
            'n_replicates_per_condition': 3,
            'dose_labels_tested': sorted(frame.dose_label.unique().tolist()),
            'dose_units': 'not stated in workbook',
            'vehicle_mean_absorbance': float(vehicle.absorbance.mean()),
            'highest_dose_label': float(highest.dose_label.iloc[0]),
            'highest_dose_mean_absorbance': float(highest.absorbance.mean()),
            'highest_dose_relative_to_vehicle': float(highest.absorbance.mean() / vehicle.absorbance.mean()),
            'highest_dose_welch_p': float(test.pvalue),
            'linear_absorbance_vs_dose_slope_per_label_unit': float(fit.slope),
            'linear_dose_p': float(fit.pvalue),
            'linear_dose_r': float(fit.rvalue),
        }
    long_path = OUT / 'trastuzumab_absorbance_long.csv'
    pd.DataFrame(rows).drop_duplicates().to_csv(long_path, index=False)
    return {
        'source': 'Zenodo record 4969104, BT-474 and ZR-75-1 Cell Absorbance.xlsx',
        'note': 'Vehicle-controlled triplicate absorbance measurements; workbook does not state dose units or assay duration. These are growth/viability proxies, not tumor-volume measurements.',
        'cell_lines': summaries,
    }


def main():
    result = {'noah': noah_analysis(), 'irsn_replication': irsn_analysis(),
              'cell_absorbance': absorbance_analysis()}
    (OUT / 'drug_response_analysis.json').write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
