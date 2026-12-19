#!/usr/bin/env python3
import duckdb
from pathlib import Path
import pandas as pd

BASE='http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/susie'
DATA=Path('/app/analysis/data')
con=duckdb.connect(); con.execute('INSTALL httpfs; LOAD httpfs;'); con.execute('SET threads=4')
for qts,qtd in [('QTS000015','QTD000316'),('QTS000015','QTD000356'),('QTS000053','QTD001000'),('QTS000035','QTD000584')]:
 url=f'{BASE}/{qts}/{qtd}/{qtd}.credible_sets.parquet'
 print('\n###',qtd,flush=True)
 try:
  schema=con.execute(f"DESCRIBE SELECT * FROM read_parquet('{url}')").df()
  print(schema[['column_name','column_type']].to_string(index=False),flush=True)
  df=con.execute(f"SELECT * FROM read_parquet('{url}') WHERE chromosome='19' AND position BETWEEN 9350000 AND 11450000").df()
  print('rows region',len(df),'columns',df.columns.tolist(),flush=True)
  if len(df):
   # Keep only TYK2 trait rows where a gene id is available, otherwise show all in region.
   if 'gene_id' in df.columns:
    df=df[df.gene_id=='ENSG00000105397']
   elif 'molecular_trait_id' in df.columns:
    df=df[df.molecular_trait_id.astype(str).str.contains('ENSG00000105397|TYK2',regex=True)]
   print('TYK2 rows',len(df),flush=True)
   df.to_parquet(DATA/f'eqtl_{qtd}_TYK2_credible_sets.parquet',index=False)
   print(df.sort_values(['cs_id','pip'],ascending=[True,False]).head(40).to_string(index=False),flush=True)
 except Exception as e:
  print('ERROR',type(e).__name__,e,flush=True)
