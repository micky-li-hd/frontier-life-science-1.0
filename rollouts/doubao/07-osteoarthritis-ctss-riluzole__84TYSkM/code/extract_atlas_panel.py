import csv
import gzip
import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path('/app')
RAW = ROOT / 'analysis/raw'
OUT = ROOT / 'analysis/results'
OUT.mkdir(exist_ok=True)

GENES = sorted(set('''
CTSS CTSB CTSD CTSK CTSL CTSZ CTSO
ACAN COL2A1 COL9A1 COL9A2 COL9A3 COL11A1 COL11A2 COMP HAPLN1 SOX9 CHAD
COL1A1 COL1A2 COL3A1 COL5A1 COL5A2 COL6A1 COL6A2 COL6A3 DCN LUM BGN FBN1 FN1 VIM S100A4 TAGLN ACTA2
COL10A1 MMP13 RUNX2 SP7 IBSP SPP1 BGLAP VEGFA HIF1A ALPL PANX3
MMP1 MMP2 MMP3 MMP8 MMP9 MMP10 MMP12 MMP14 MMP15 MMP16 MMP17 MMP19
ADAMTS1 ADAMTS4 ADAMTS5 ADAMTS7 ADAMTS8 ADAMTS9 ADAMTS12 ADAMTS15 ADAM10 ADAM17
PLAU PLAT SERPINE1 TIMP1 TIMP2 TIMP3
IL1B IL1A IL6 CXCL8 CXCL1 CXCL2 CXCL3 CXCL6 CCL2 CCL3 CCL4 CCL5
NFKB1 NFKBIA TNF TNFAIP3 PTGS2 NOS2 IFNG STAT1 IRF1
PTPRC CD3D CD3E CD19 MS4A1 CD14 FCGR3A CD68 CD163 MRC1 LYZ S100A8 S100A9 C1QA C1QB C1QC TREM2
PECAM1 VWF CDH5 KDR FLT1 EMCN RGS5 MCAM
MKI67 TOP2A CCNB1 CDK1
CHI3L1 CILP CILP2 PRG4 CLU GPX3 SOD2 FOS JUN
MT-ND1 MT-ND2 MT-CO1 MT-CO2 MT-ATP6 MT-CO3 MT-ND3 MT-ND4 MT-ND5 MT-ND6
'''.split()))

metadata = {}
with gzip.open(RAW / 'GSE255460_metadata.csv.gz', 'rt') as handle:
    for row in csv.DictReader(handle):
        metadata[row['X']] = row

matrix_rows = {}
with tarfile.open(RAW / 'GSE255460_sc_counts.txt.tar.gz', 'r:gz') as archive:
    member = archive.next()
    if member.name != 'sc_counts.txt':
        raise RuntimeError(f'Unexpected tar member {member.name}')
    handle = archive.extractfile(member)
    header = handle.readline().decode().rstrip('\n').split('\t')
    cells = header[1:] if header and header[0] == '' else header
    if len(cells) != len(metadata):
        raise RuntimeError(f'Header has {len(cells)} cells; metadata has {len(metadata)}')
    matched = []
    for cell in cells:
        prefix, suffix = cell.rsplit('.', 1)
        metadata_name = prefix + '-' + suffix
        if metadata_name not in metadata and prefix.startswith('X'):
            metadata_name = prefix[1:] + '-' + suffix
        if metadata_name not in metadata:
            raise RuntimeError(f'No metadata match for {cell} / {metadata_name}')
        matched.append(metadata_name)
    found = set()
    for raw_line in handle:
        gene, values = raw_line.split(b'\t', 1)
        gene = gene.decode()
        if gene in GENES:
            matrix_rows[gene] = np.fromstring(values.decode(), sep='\t', dtype=np.float32)
            found.add(gene)
    missing = sorted(set(GENES) - found)
    genes = sorted(matrix_rows)
    counts = np.vstack([matrix_rows[gene] for gene in genes])

frame = pd.DataFrame(counts, index=genes, columns=matched)
frame.to_pickle(OUT / 'atlas_panel_counts.pkl')
meta = pd.DataFrame([metadata[cell] for cell in matched], index=matched)
meta['donor'] = [row['sample'] if row['trait'] == 'OA' else row['ID'] for _, row in meta.iterrows()]
meta['region'] = meta['ID']
meta.to_csv(OUT / 'atlas_cell_metadata.csv')
summary = {
    'cells': len(cells),
    'genes_requested': len(GENES),
    'genes_found': len(genes),
    'missing_genes': missing,
    'metadata_celltype_counts': meta['celltype'].value_counts().to_dict(),
    'donors': meta.groupby('donor')['trait'].first().to_dict(),
    'matrix_shape': list(frame.shape),
}
(OUT / 'atlas_extraction_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
print('CTSS total counts by celltype')
print(frame.loc['CTSS'].groupby(meta['celltype']).sum().sort_values(ascending=False).to_string())
