import duckdb,time,json,pandas as pd
from pathlib import Path
BASE='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats'
datasets={
 'GTEx_blood_txrev_QTD000359':('QTS000015','QTD000359','txrev'),
 'GTEx_blood_leafcutter_QTD000360':('QTS000015','QTD000360','leafcutter'),
 'Schmiedel_Th2_txrev_QTD000457':('QTS000026','QTD000457','txrev'),
 'Schmiedel_Th2_leafcutter_QTD000458':('QTS000026','QTD000458','leafcutter'),
 'Schmiedel_Th2_exon_QTD000455':('QTS000026','QTD000455','exon'),
}
con=duckdb.connect();con.execute('INSTALL httpfs; LOAD httpfs;');con.execute('SET http_timeout=120;')
summary={}
for name,(study,ds,method) in datasets.items():
 url=f'{BASE}/{study}/{ds}/{ds}.cc.parquet'
 print('QUERY',name,flush=True);t=time.time()
 try:
  desc=con.execute(f"DESCRIBE SELECT * FROM read_parquet('{url}')").fetchall();cols=[x[0] for x in desc]
  q=f"""SELECT * FROM read_parquet('{url}') WHERE chromosome='16'
   AND position BETWEEN 27000000 AND 27700000
   AND (molecular_trait_id LIKE 'ENSG00000077238%' OR molecular_trait_object_id='ENSG00000077238' OR gene_id='ENSG00000077238')"""
  df=con.execute(q).df();out=f'/app/analysis/data/sqtl_{name}.tsv';df.to_csv(out,sep='\t',index=False)
  summary[name]={'rows':len(df),'columns':cols,'seconds':round(time.time()-t,2)}
  print(' rows',len(df),'cols',cols,flush=True)
  if len(df):
   show=[c for c in ['molecular_trait_id','position','rsid','pvalue','beta','se','cs_id','pip','cs_min_r2'] if c in df]
   print(df.nsmallest(10,'pvalue')[show].to_string(index=False),flush=True)
 except Exception as e:
  summary[name]={'error':repr(e),'seconds':round(time.time()-t,2)};print(' ERROR',repr(e),flush=True)
Path('/app/analysis/results/sqtl_query_summary.json').write_text(json.dumps(summary,indent=2))
