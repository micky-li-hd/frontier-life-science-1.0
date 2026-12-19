#!/usr/bin/env python3
import json
import time
import openpyxl

PATH = "analysis/raw/toxcast_varmat_v41.xlsx"
TARGETS = {"DTXSID4020321": "chlorpheniramine maleate", "DTXSID4049036": "dexchlorpheniramine hydrochloride"}
ENDPOINTS = [
    "NVS_GPCR_bH1", "NVS_GPCR_hH1", "ERF_GPCR_binding_hHRH1", "ERF_CR_GPCR_binding_hHRH1", "ATG_GPCR_HRH1_TRANS"
]
wb = openpyxl.load_workbook(PATH, read_only=True, data_only=True)
results = {"targets": TARGETS, "endpoints": ENDPOINTS, "sheets": {}}
for sheet in ["ac50", "ac50_verbose", "acc", "mc_hitc", "sc_hitc", "resp_max", "max_med"]:
    start = time.time()
    ws = wb[sheet]
    rows = ws.iter_rows(values_only=True)
    header = list(next(rows))
    if sheet == "ac50":
        with open("analysis/processed/toxcast_varmat_columns.json", "w") as handle:
            json.dump(header, handle)
    positions = {name: header.index(name) for name in ENDPOINTS if name in header}
    print(sheet, "columns", positions, flush=True)
    found = {}
    for row_number, row in enumerate(rows, start=2):
        if row[0] in TARGETS:
            item = {name: row[index] for name, index in positions.items()}
            item["chnm"] = row[1]
            item["row"] = row_number
            found[row[0]] = item
    results["sheets"][sheet] = found
    print(" ", found, "seconds", round(time.time() - start, 1), flush=True)
wb.close()
with open("analysis/processed/toxcast_chlorpheniramine_hrh1.json", "w") as handle:
    json.dump(results, handle, indent=2, default=str)
print(json.dumps(results, indent=2, default=str))
