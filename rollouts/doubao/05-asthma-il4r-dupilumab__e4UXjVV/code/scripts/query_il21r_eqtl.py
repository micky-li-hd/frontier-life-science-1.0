from pathlib import Path
import duckdb

BASE = 'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats'
GENE = 'ENSG00000103522'
con = duckdb.connect()
con.execute('INSTALL httpfs; LOAD httpfs;')
con.execute('SET http_timeout=180;')
for label, study, dataset in [
    ('GTEx_v10_blood', 'QTS000015', 'QTD000356'),
    ('OneK1K_CD4_TEM', 'QTS000048', 'QTD000892'),
    ('Nathan_CD4_Th2', 'QTS000040', 'QTD000677'),
]:
    url = f'{BASE}/{study}/{dataset}/{dataset}.all.parquet'
    print('QUERY', label, flush=True)
    q = f"""SELECT * FROM read_parquet('{url}')
            WHERE chromosome='16' AND position BETWEEN 27000000 AND 27700000
              AND (molecular_trait_id='{GENE}' OR gene_id='{GENE}')"""
    df = con.execute(q).df()
    out = Path(f'/app/analysis/data/eqtl_IL21R_{label}_{dataset}.tsv')
    df.to_csv(out, sep='\t', index=False)
    print('rows', len(df), flush=True)
    if len(df):
        print(df.nsmallest(8, 'pvalue')[['position','ref','alt','rsid','pvalue','beta','se']].to_string(index=False), flush=True)
