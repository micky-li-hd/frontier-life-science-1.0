#!/usr/bin/env python3
"""Extract all GTEx v10 eQTL Catalogue tests across the CACNA1C locus via Parquet."""
import json
import time
from pathlib import Path

import duckdb

DATASETS = {
    "Artery_Aorta": "QTD000131",
    "Artery_Tibial": "QTD000141",
    "Heart_Left_Ventricle": "QTD000256",
    "Whole_Blood": "QTD000356",
}
START, END = 900_000, 3_100_000
OUTDIR = Path("analysis/tables/eqtl")
OUTDIR.mkdir(parents=True, exist_ok=True)
con = duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs;")
con.execute("SET enable_progress_bar=false;")
con.execute("SET threads=4;")
con.execute("SET http_retries=8;")
con.execute("SET http_retry_wait_ms=2000;")

for tissue, qtd in DATASETS.items():
    url = (f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/"
           f"QTS000015/{qtd}/{qtd}.all.parquet")
    out = OUTDIR / f"{tissue}_{qtd}_chr12_{START}_{END}.tsv"
    print(f"QUERY {tissue} {qtd}", flush=True)
    started = time.time()
    sql = f"""
        COPY (
            SELECT chromosome, position, ref, alt, variant, rsid,
                   molecular_trait_id, gene_id, maf, pvalue, beta, se,
                   ac, an, r2, median_tpm
            FROM read_parquet('{url}')
            WHERE chromosome = '12' AND position BETWEEN {START} AND {END}
        ) TO '{out}' (HEADER, DELIMITER '\t')
    """
    con.execute(sql)
    print(f"DONE {out} bytes={out.stat().st_size} elapsed={time.time()-started:.1f}s", flush=True)
con.close()
