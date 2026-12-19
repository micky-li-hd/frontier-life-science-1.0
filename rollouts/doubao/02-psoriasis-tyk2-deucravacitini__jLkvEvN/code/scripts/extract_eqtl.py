#!/usr/bin/env python3
import sys
import time
from pathlib import Path
import duckdb

BASE = "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8"
GENE = "ENSG00000105397"

def main():
    datasets = sys.argv[1:] or ["QTS000015/QTD000316", "QTS000015/QTD000356", "QTS000053/QTD001000"]
    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs;")
    con.execute("SET threads=4")
    con.execute("SET http_timeout=120000")
    for dataset in datasets:
        qts, qtd = dataset.split("/")
        url = f"{BASE}/sumstats/{qts}/{qtd}/{qtd}.all.parquet"
        out = Path(f"/app/analysis/data/eqtl_{qtd}_TYK2.parquet")
        print(f"QUERY {qtd}", flush=True)
        start = time.time()
        query = f"""
            SELECT * FROM read_parquet('{url}')
            WHERE chromosome = '19'
              AND position BETWEEN 9350000 AND 11450000
              AND gene_id = '{GENE}'
        """
        df = con.execute(query).fetchdf()
        print(f"{qtd}: {len(df)} rows in {time.time()-start:.1f}s", flush=True)
        df.to_parquet(out, index=False)
        if len(df):
            print(df.head(3).to_string(), flush=True)
            print(df[["chromosome","position","ref","alt","variant","maf","pvalue","beta","se","rsid"]].head(3).to_string(index=False), flush=True)

if __name__ == "__main__":
    main()
