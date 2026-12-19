import duckdb,pandas as pd
con=duckdb.connect();con.execute('INSTALL httpfs;LOAD httpfs;');con.execute('SET http_timeout=120;')
base='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/susie'
for study,ds in [('QTS000015','QTD000356'),('QTS000015','QTD000359'),('QTS000015','QTD000360'),('QTS000048','QTD000891')]:
 url=f'{base}/{study}/{ds}/{ds}.credible_sets.parquet'
 print('\n###',ds,flush=True)
 try:
  cols=[x[0] for x in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{url}')").fetchall()]
  print('columns',cols)
  gene_col='gene_id' if 'gene_id' in cols else 'molecular_trait_object_id'
  df=con.execute(f"SELECT * FROM read_parquet('{url}') WHERE gene_id='ENSG00000077238' OR molecular_trait_object_id='ENSG00000077238'").df()
  df.to_csv(f'/app/analysis/results/susie_{ds}_IL4R_credible_sets.tsv',sep='\t',index=False)
  print('rows',len(df),'traits',df.molecular_trait_id.nunique() if len(df) else 0)
  if len(df):
   show=[c for c in ['molecular_trait_id','cs_id','region','cs_size','cs_min_r2','variant','rsid','pip','z'] if c in df]
   print(df[show].sort_values(['molecular_trait_id','cs_id','pip'],ascending=[True,True,False]).groupby(['molecular_trait_id','cs_id']).head(3).to_string(index=False))
 except Exception as e: print('ERROR',repr(e))
