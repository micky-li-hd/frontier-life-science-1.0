#!/usr/bin/env python3
"""Download the exact public raw inputs used by the analysis; existing files are reused."""
import gzip
import json
import subprocess
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"


def valid(path):
    if not path.exists() or path.stat().st_size == 0:
        return False
    if path.suffix == ".gz":
        try:
            with gzip.open(path, "rb") as handle:
                handle.read(1)
            return True
        except Exception:
            return False
    if path.suffix == ".json":
        try:
            json.loads(path.read_text())
            return True
        except Exception:
            return False
    if path.suffix == ".xlsx":
        return zipfile.is_zipfile(path)
    return True


def fetch(url, relative):
    dest = RAW / relative
    if valid(dest):
        print("reuse", relative)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(4):
        result = subprocess.run([
            "curl", "-sSL", "--retry", "3", "--retry-all-errors", "--max-time", "240",
            url, "-o", str(dest),
        ])
        if result.returncode == 0 and valid(dest):
            print("downloaded", relative, dest.stat().st_size)
            return
        print("retry", relative, attempt + 1)
    raise RuntimeError(f"Could not download valid {url}")


fetch("https://rest.uniprot.org/uniprotkb/P12883.fasta", "P12883.fasta")
fetch("https://rest.uniprot.org/uniprotkb/P12883.json", "P12883.json")
for gene in ["MYH7", "MYH6"]:
    fetch(f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{gene}?content-type=application/json",
          f"ensembl_{gene}.json")
fetch("https://rest.ensembl.org/sequence/region/human/14:23412732-23436137:1?content-type=text/plain",
      "chr14_MYH7_forward.fa")
fetch("https://rest.ensembl.org/phenotype/region/human/14:23412732-23436137?content-type=application/json",
      "ensembl_MYH7_phenotype_region.json")

constraint_query = {
    "query": ("{ gene(gene_symbol: \"MYH7\", reference_genome: GRCh38) { gnomad_constraint { "
              "exp_lof obs_lof oe_lof oe_lof_upper lof_z pLI exp_mis obs_mis oe_mis "
              "oe_mis_upper mis_z exp_syn obs_syn oe_syn syn_z flags } } }")
}
query_path = RAW / "gnomad_constraint_query.json"
query_path.write_text(json.dumps(constraint_query))
if not valid(RAW / "gnomad_MYH7_constraint.json"):
    for attempt in range(4):
        result = subprocess.run([
            "curl", "-sSL", "--retry", "3", "--retry-all-errors", "--max-time", "120",
            "-H", "Content-Type: application/json", "--data-binary", f"@{query_path}",
            "https://gnomad.broadinstitute.org/api", "-o", str(RAW / "gnomad_MYH7_constraint.json"),
        ])
        if result.returncode == 0 and valid(RAW / "gnomad_MYH7_constraint.json"):
            break
    else:
        raise RuntimeError("Could not download gnomAD constraint")
print("reuse/download gnomad_MYH7_constraint.json")

for pdb_id in ["8QYP", "8QYQ", "8QYU", "8QYR", "9GZ1", "9GZ2", "9YP9", "9YR7",
               "9YOP", "9YP4", "9YRG", "9YRH", "9HTF", "9HTG"]:
    fetch(f"https://files.rcsb.org/download/{pdb_id}.cif.gz", f"{pdb_id}.cif.gz")
fetch("https://files.rcsb.org/ligands/download/XB2.cif", "XB2.cif")

rcsb_query = {
    "query": {"type": "terminal", "service": "full_text",
              "parameters": {"value": "mavacamten"}},
    "return_type": "entry",
    "request_options": {"paginate": {"start": 0, "rows": 100}},
}
rcsb_query_path = RAW / "rcsb_mavacamten_query.json"
rcsb_query_path.write_text(json.dumps(rcsb_query, indent=2))
rcsb_search_path = RAW / "rcsb_mavacamten_search.json"
if not valid(rcsb_search_path):
    for attempt in range(4):
        result = subprocess.run([
            "curl", "-sSL", "--retry", "3", "--retry-all-errors", "--max-time", "180",
            "-H", "Content-Type: application/json", "--data-binary", f"@{rcsb_query_path}",
            "https://search.rcsb.org/rcsbsearch/v2/query", "-o", str(rcsb_search_path),
        ])
        if result.returncode == 0 and valid(rcsb_search_path):
            print("downloaded", rcsb_search_path.name, rcsb_search_path.stat().st_size)
            break
        print("retry rcsb search", attempt + 1)
    else:
        raise RuntimeError("Could not download RCSB mavacamten search")
else:
    print("reuse", rcsb_search_path.name)

fetch("https://www.ebi.ac.uk/gwas/rest/api/v2/studies?disease_trait=Hypertrophic%20cardiomyopathy&page=0&size=100",
      "gwas_hcm_studies.json")
fetch(("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
       "GCST90435001-GCST90436000/GCST90435254/harmonised/GCST90435254.h.tsv.gz-meta.yaml"),
      "GCST90435254_harmonised_meta.yaml")

figshare_dir = RAW / "figshare_27214230"
figshare_dir.mkdir(exist_ok=True)
manifest_path = RAW / "figshare_27214230_files.json"
if not manifest_path.exists():
    manifest_path.write_text(json.dumps([{
        "name": "Donor_Mava_Isometric_Force_pCa.xlsx", "size": 81570,
        "download_url": "https://ndownloader.figshare.com/files/49769172",
    }], indent=2))
fetch("https://ndownloader.figshare.com/files/49769172",
      "figshare_27214230/Donor_Mava_Isometric_Force_pCa.xlsx")
