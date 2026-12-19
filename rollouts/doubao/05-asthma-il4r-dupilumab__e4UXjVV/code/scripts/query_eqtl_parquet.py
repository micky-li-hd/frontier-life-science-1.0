import duckdb,time,json
from pathlib import Path
BASE='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats'
datasets={
 'DICE_Th2_QTD001017':('QTS000056','QTD001017'),
 'OneK1K_CD4_TEM_QTD000892':('QTS000048','QTD000892'),
 'OneK1K_CD4_Tcm_naive_helper_QTD000891':('QTS000048','QTD000891'),
 'Natri_lung_interstitial_mac_QTD000925':('QTS000051','QTD000925'),
 'GTEx_v10_blood_QTD000356':('QTS000015','QTD000356'),
}
con=duckdb.connect()
con.execute('INSTALL httpfs; LOAD httpfs;')
con.execute('SET http_timeout=120;')
summary={}
for name,(study,ds) in datasets.items():
 url=f'{BASE}/{study}/{ds}/{ds}.all.parquet'
 out=Path(f'/app/analysis/data/eqtl_{name}_IL4R.parquet.tsv')
 print('QUERY',name,flush=True);t=time.time()
 try:
  desc=con.execute(f"DESCRIBE SELECT * FROM read_parquet('{url}')").fetchall()
  cols=[x[0] for x in desc]; print(' columns',cols,flush=True)
  gene_col='gene_id' if 'gene_id' in cols else 'molecular_trait_object_id'
  q=f"""SELECT * FROM read_parquet('{url}')
        WHERE chromosome='16' AND position BETWEEN 27000000 AND 27700000
          AND (molecular_trait_id='ENSG00000077238' OR gene_id='ENSG00000077238')"""
  df=con.execute(q).df()
  df.to_csv(out,sep='\t',index=False)
  summary[name]={'rows':len(df),'seconds':round(time.time()-t,2),'columns':cols}
  print(' rows',len(df),'seconds',round(time.time()-t,2),flush=True)
  if len(df):
   print(df.nsmallest(5,'pvalue')[['position','ref','alt','rsid','pvalue','beta','se']].to_string(index=False),flush=True)
 except Exception as e:
  summary[name]={'error':repr(e),'seconds':round(time.time()-t,2)}
  print(' ERROR',repr(e),flush=True)
Path('/app/analysis/results/eqtl_parquet_query_summary.json').write_text(json.dumps(summary,indent=2))
