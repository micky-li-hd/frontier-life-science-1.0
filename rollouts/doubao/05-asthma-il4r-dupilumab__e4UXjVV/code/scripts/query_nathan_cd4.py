import json
import time
from pathlib import Path

import duckdb


BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats"
DATASETS = {
    "Nathan_CD4_Th2_QTD000677": "QTD000677",
    "Nathan_CD4_CD161pos_Th2_QTD000668": "QTD000668",
    "Nathan_CD4_Th1_QTD000683": "QTD000683",
    "Nathan_CD4_Th17_QTD000688": "QTD000688",
    "Nathan_CD4_CCR4posICOSpos_central_QTD000660": "QTD000660",
    "Nathan_CD4_Treg_QTD000687": "QTD000687",
}

con = duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs;")
con.execute("SET http_timeout=180;")
summary = {}
for label, dataset in DATASETS.items():
    url = f"{BASE}/QTS000040/{dataset}/{dataset}.all.parquet"
    out = Path(f"/app/analysis/data/eqtl_{label}_IL4R.parquet.tsv")
    print("QUERY", label, flush=True)
    started = time.time()
    try:
        query = f"""
            SELECT * FROM read_parquet('{url}')
            WHERE chromosome='16' AND position BETWEEN 27000000 AND 27700000
              AND (molecular_trait_id='ENSG00000077238'
                   OR gene_id='ENSG00000077238')
        """
        frame = con.execute(query).df()
        frame.to_csv(out, sep="\t", index=False)
        summary[label] = {"rows": len(frame), "seconds": round(time.time() - started, 2)}
        print(" rows", len(frame), "seconds", summary[label]["seconds"], flush=True)
        if len(frame):
            print(frame.nsmallest(5, "pvalue")[
                ["position", "ref", "alt", "rsid", "pvalue", "beta", "se"]
            ].to_string(index=False), flush=True)
    except Exception as exc:
        summary[label] = {"error": repr(exc), "seconds": round(time.time() - started, 2)}
        print(" ERROR", repr(exc), flush=True)

Path("/app/analysis/results/nathan_query_summary.json").write_text(
    json.dumps(summary, indent=2)
)
