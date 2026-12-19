import time
from pathlib import Path
import duckdb

BASE = 'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats'
DATASETS = {
    'Schmiedel_Th2_memory_QTD000454': ('QTS000026', 'QTD000454'),
    'Schmiedel_Th1_QTD000449': ('QTS000026', 'QTD000449'),
    'Schmiedel_Th17_QTD000444': ('QTS000026', 'QTD000444'),
    'Schmiedel_CD4_activated_QTD000484': ('QTS000026', 'QTD000484'),
    'BLUEPRINT_CD4T_QTD000031': ('QTS000002', 'QTD000031'),
    'GTEx_v10_lung_QTD000271': ('QTS000015', 'QTD000271'),
}
con = duckdb.connect()
con.execute('INSTALL httpfs; LOAD httpfs;')
con.execute('SET http_timeout=180;')
for label, (study, dataset) in DATASETS.items():
    url = f'{BASE}/{study}/{dataset}/{dataset}.all.parquet'
    print('QUERY', label, flush=True)
    started = time.time()
    q = f"""SELECT * FROM read_parquet('{url}')
            WHERE chromosome='16' AND position BETWEEN 27000000 AND 27700000
              AND (molecular_trait_id='ENSG00000077238'
                   OR gene_id='ENSG00000077238')"""
    df = con.execute(q).df()
    out = Path(f'/app/analysis/data/eqtl_{label}_IL4R.r8.parquet.tsv')
    df.to_csv(out, sep='\t', index=False)
    print(' rows', len(df), 'seconds', round(time.time()-started, 1), flush=True)
    if len(df):
        print(df.nsmallest(3, 'pvalue')[['position','rsid','pvalue','beta','se','an']].to_string(index=False), flush=True)
