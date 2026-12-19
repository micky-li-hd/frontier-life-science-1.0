#!/usr/bin/env python3
"""Annotate all unique HCM SNV alleles with Ensembl VEP on MANE/canonical MYH7."""
import gzip
import json
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "vep_batches"
RAW.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "analysis" / "tables" / "clinvar_vep_canonical.json"
from genomic_config import MYH7_START as GENE_START, MYH7_TRANSCRIPT
SEQ = "".join((ROOT / "data/raw/chr14_MYH7_forward.fa").read_text().split())
URL = ("https://rest.ensembl.org/vep/homo_sapiens/region?"
       "content-type=application/json;canonical=1;hgvs=1;numbers=1")

rows = json.loads((ROOT / "analysis/tables/clinvar_hcm_assertions.json").read_text())
alleles = {}
for row in rows:
    if row["start"] == row["end"] and len(row["risk_allele"]) == 1 and row["risk_allele"] in "ACGT":
        pos = row["start"]
        ref = SEQ[pos - GENE_START]
        alt = row["risk_allele"]
        alleles[(pos, alt)] = f"14 {pos} . {ref} {alt} . . ."

assert all(SEQ[pos - GENE_START] != alt for (pos, alt) in alleles)
print(f"reference/alternative check passed for {len(alleles)} alleles")
expected_ids = {}
for row in rows:
    if row["start"] == row["end"] and len(row["risk_allele"]) == 1 and row["risk_allele"] in "ACGT":
        expected_ids.setdefault((row["start"], row["risk_allele"]), set()).add(row["variant_id"])
qc = {
    "n_locus_alt": len(alleles),
    "n_expected_id_colocated": 0,
    "n_alt_confirmed_in_allele_string": 0,
    "n_clin_sig_allele_present": 0,
    "n_clin_sig_alt_confirmed": 0,
    "n_without_expected_id_colocated": 0,
    "mismatches": [],
}
items = sorted(alleles.items())
annotations = {}
batch_size = 200
for start in range(0, len(items), batch_size):
    batch = items[start:start + batch_size]
    batch_num = start // batch_size
    raw_path = RAW / f"batch_{batch_num:02d}.json.gz"
    if raw_path.exists():
        with gzip.open(raw_path, "rt") as handle:
            response = json.load(handle)
    else:
        payload = {"variants": [text for _, text in batch]}
        request_path = RAW / f"request_{batch_num:02d}.json"
        request_path.write_text(json.dumps(payload))
        last_error = None
        for attempt in range(5):
            result = subprocess.run([
                "curl", "-sSL", "--retry", "3", "--retry-all-errors", "--max-time", "300",
                "-H", "Content-Type: application/json", "-H", "Accept: application/json",
                "--data-binary", f"@{request_path}", URL,
            ], capture_output=True)
            if result.returncode == 0:
                try:
                    response = json.loads(result.stdout)
                    if isinstance(response, list):
                        break
                    last_error = response
                except Exception as exc:
                    last_error = str(exc)
            else:
                last_error = result.stderr.decode(errors="replace")
            print(f"batch {batch_num} attempt {attempt + 1} failed: {str(last_error)[:300]}", flush=True)
            time.sleep(3 * (attempt + 1))
        else:
            raise RuntimeError(f"VEP batch {batch_num} failed: {last_error}")
        with gzip.open(raw_path, "wt") as handle:
            json.dump(response, handle)
        request_path.unlink()
    by_input = {entry.get("input"): entry for entry in response}
    for (pos, alt), text in batch:
        entry = by_input.get(text)
        if entry is None:
            raise RuntimeError(f"Missing VEP response for {text}")
        matching = [c for c in entry.get("colocated_variants", [])
                    if c.get("id") in expected_ids.get((pos, alt), set())]
        if matching:
            qc["n_expected_id_colocated"] += 1
            colocated_alleles = [allele for c in matching
                                 for allele in str(c.get("allele_string", "")).split("/")]
            if alt in colocated_alleles:
                qc["n_alt_confirmed_in_allele_string"] += 1
            else:
                qc["mismatches"].append({"pos": pos, "alt": alt, "type": "allele_string",
                                         "colocated": [(c.get("id"), c.get("allele_string"))
                                                       for c in matching]})
            clin_parts = [part for c in matching
                          for part in str(c.get("clin_sig_allele", "")).split(";") if part]
            if clin_parts:
                qc["n_clin_sig_allele_present"] += 1
                if any(part.startswith(alt + ":") for part in clin_parts):
                    qc["n_clin_sig_alt_confirmed"] += 1
                else:
                    qc["mismatches"].append({"pos": pos, "alt": alt, "type": "clin_sig_allele",
                                             "clin_sig_allele": clin_parts})
        else:
            qc["n_without_expected_id_colocated"] += 1
        canonical = [t for t in entry.get("transcript_consequences", [])
                     if t.get("transcript_id") == MYH7_TRANSCRIPT
                     and t.get("variant_allele") == alt]
        if len(canonical) != 1:
            raise RuntimeError(f"Expected one canonical annotation for {text}, got {len(canonical)}")
        t = canonical[0]
        annotations[f"{pos}:{alt}"] = {
            "input": text,
            "consequence_terms": t.get("consequence_terms", []),
            "impact": t.get("impact"),
            "hgvsc": t.get("hgvsc", ""),
            "hgvsp": t.get("hgvsp", ""),
            "protein_start": t.get("protein_start"),
            "protein_end": t.get("protein_end"),
            "amino_acids": t.get("amino_acids", ""),
            "codons": t.get("codons", ""),
        }
    print(f"batch {batch_num}: {len(batch)} variants; cumulative {len(annotations)}", flush=True)

qc_path = OUT.parent / "clinvar_vep_qc.json"
qc_path.write_text(json.dumps(qc, indent=2))
if qc["mismatches"]:
    raise RuntimeError(f"VEP allele-orientation mismatches: {qc['mismatches'][:5]}")
print("allele QC:", {k: v for k, v in qc.items() if k != "mismatches"})
OUT.write_text(json.dumps(annotations, indent=2))
print(f"wrote {len(annotations)} canonical annotations to {OUT}")
