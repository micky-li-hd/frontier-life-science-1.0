#!/usr/bin/env python3
import csv
import gzip
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path('/app')
OUT = ROOT / 'analysis/processed'
OUT.mkdir(exist_ok=True)
PANEL = [
    'HRH1', 'HRH2', 'HRH3', 'HRH4',
    'PECAM1', 'VWF', 'KDR', 'FLT1', 'CLDN5', 'EGFL7', 'RAMP2', 'EMCN',
    'AQP1', 'ESAM', 'CDH5', 'TIE1', 'TEK', 'ROBO4',
    'RGS5', 'PDGFRB', 'ACTA2', 'PTPRC', 'COL1A1', 'DCN',
    'TRPV1', 'TRPA1', 'RET', 'NTRK1', 'CALCA', 'SNAP25', 'TUBB3',
]
ENDO = ['PECAM1', 'VWF', 'KDR', 'FLT1', 'CLDN5', 'EGFL7', 'RAMP2', 'EMCN',
        'AQP1', 'ESAM', 'CDH5', 'TIE1', 'TEK', 'ROBO4']
NEURAL = ['TRPV1', 'TRPA1', 'RET', 'NTRK1', 'CALCA', 'SNAP25', 'TUBB3']


def process(path):
    path = Path(path)
    filename = path.name
    gsm = filename.split('_')[0]
    if gsm == 'GSM6276892': donor, sex = 'male_1', 'male'
    elif gsm == 'GSM6276893': donor, sex = 'male_2', 'male'
    elif gsm == 'GSM6276894': donor, sex = 'female_1', 'female'
    elif gsm == 'GSM6276895': donor, sex = 'female_2', 'female'
    elif gsm == 'GSM6276896': donor, sex = 'control', 'unknown'
    elif gsm == 'GSM6276897': donor, sex = 'AR', 'unknown'
    else: donor, sex = 'unknown', 'unknown'
    print(f'processing {filename}', flush=True)
    selected = set(PANEL)
    values = {}
    header = None
    found = set()
    with gzip.open(path, 'rt', newline='') as handle:
        for line in handle:
            first = line.split(',', 1)[0].strip('"')
            if header is None:
                row = next(csv.reader([line]))
                header = row[1:]
                print(' cells', len(header), flush=True)
                continue
            gene = first.upper()
            if gene in selected:
                row = next(csv.reader([line]))
                if len(row) - 1 != len(header):
                    raise ValueError((first, len(row) - 1, len(header)))
                if gene in values:
                    raise ValueError(f'duplicate row {gene}')
                values[gene] = np.asarray(row[1:], dtype=np.float32)
                found.add(gene)
    missing = sorted(selected - found)
    print(' found', len(found), 'missing', missing, flush=True)
    n = len(header)
    data = {'barcode': header, 'GSM': gsm, 'donor': donor, 'sex': sex}
    for gene in PANEL:
        data[gene] = values.get(gene, np.zeros(n, dtype=np.float32))
    cells = pd.DataFrame(data)
    cells['HRH1_detected'] = cells['HRH1'] > 0
    cells['endothelial_marker_count'] = (cells[ENDO] > 0).sum(axis=1)
    cells['endothelial_like_2plus'] = cells['endothelial_marker_count'] >= 2
    cells['endothelial_like_3plus'] = cells['endothelial_marker_count'] >= 3
    cells['neural_marker_count'] = (cells[NEURAL] > 0).sum(axis=1)
    cells['PTPRC_detected'] = cells['PTPRC'] > 0
    return cells, {'GSM': gsm, 'donor': donor, 'sex': sex, 'file': filename,
                   'n_cells': n, 'missing_panel_genes': missing}


def summarize(cells, meta):
    row = dict(meta)
    row.update({
        'HRH1_positive': int(cells.HRH1_detected.sum()),
        'HRH1_fraction': float(cells.HRH1_detected.mean()),
        'HRH1_sum_normalized': float(cells.HRH1.sum()),
        'HRH1_nonzero_median_normalized': float(cells.loc[cells.HRH1 > 0, 'HRH1'].median()) if cells.HRH1_detected.any() else None,
        'endothelial_2plus_n': int(cells.endothelial_like_2plus.sum()),
        'endothelial_2plus_HRH1_positive': int((cells.endothelial_like_2plus & cells.HRH1_detected).sum()),
        'endothelial_3plus_n': int(cells.endothelial_like_3plus.sum()),
        'endothelial_3plus_HRH1_positive': int((cells.endothelial_like_3plus & cells.HRH1_detected).sum()),
        'PTPRC_positive_n': int(cells.PTPRC_detected.sum()),
        'neural_3plus_n': int((cells.neural_marker_count >= 3).sum()),
    })
    for threshold in [0.25, 0.5, 1.0]:
        row[f'HRH1_gt_{threshold}'] = int((cells.HRH1 > threshold).sum())
    return row


def main(paths):
    all_cells = []
    sample_rows = []
    for path in paths:
        cells, meta = process(path)
        sample_rows.append(summarize(cells, meta))
        all_cells.append(cells)
    cells = pd.concat(all_cells, ignore_index=True)
    cells.to_csv(OUT / 'nasal_ec_mouse_cells_panel.tsv.gz', sep='\t', index=False, compression='gzip')
    summary = {'samples': sample_rows}
    for label, mask in [
        ('all_sorted_cells', np.ones(len(cells), dtype=bool)),
        ('endothelial_2plus', cells.endothelial_like_2plus.values),
        ('endothelial_3plus', cells.endothelial_like_3plus.values),
        ('HRH1_positive', cells.HRH1_detected.values),
    ]:
        group = cells[mask]
        summary[label] = {
            'n': int(len(group)),
            'HRH1_positive': int(group.HRH1_detected.sum()),
            'HRH1_fraction': float(group.HRH1_detected.mean()) if len(group) else None,
        }
    pos = cells[cells.HRH1_detected]
    summary['HRH1_positive_marker_codetection'] = {
        gene: int((pos[gene] > 0).sum()) for gene in PANEL[4:]
    }
    summary['by_donor_endothelial_2plus'] = []
    for donor, group in cells[cells.endothelial_like_2plus].groupby('donor'):
        summary['by_donor_endothelial_2plus'].append({
            'donor': donor, 'n': int(len(group)),
            'HRH1_positive': int(group.HRH1_detected.sum()),
            'fraction': float(group.HRH1_detected.mean()),
        })
    with open(OUT / 'nasal_ec_mouse_summary.json', 'w') as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2), flush=True)

if __name__ == '__main__':
    main(sys.argv[1:])
