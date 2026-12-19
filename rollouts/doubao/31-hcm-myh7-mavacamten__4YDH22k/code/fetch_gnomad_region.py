#!/usr/bin/env python3
"""Stream the MYH7 region from gnomAD v4.1 exome sites and retain canonical VEP rows."""
import csv
import json
import re
import time
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis" / "tables" / "gnomad_myh7_canonical.tsv"
from genomic_config import MYH7_CHROM, MYH7_START, MYH7_END, MYH7_TRANSCRIPT
URL = ("https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/"
       "gnomad.exomes.v4.1.sites.chr14.vcf.bgz")
REGION = ("chr" + MYH7_CHROM, MYH7_START, MYH7_END + 1)

for attempt in range(4):
    try:
        tabix = pysam.TabixFile(URL, index=URL + ".tbi")
        header_lines = list(tabix.header)
        break
    except Exception:
        if attempt == 3:
            raise
        time.sleep(3 * (attempt + 1))

vep_format = None
for line in header_lines:
    if line.startswith("##INFO=<ID=vep,"):
        match = re.search(r"Format: ([^\"]+)", line)
        if match:
            vep_format = match.group(1).split("|")
if vep_format is None:
    raise RuntimeError("Could not parse VEP field format")

fields = ["chrom", "pos", "ref", "alt", "rsid", "filter", "AC", "AN", "AF", "nhomalt",
          "vep_consequence", "hgvsc", "hgvsp", "protein_position", "amino_acids",
          "cds_position", "cadd_phred", "phylop", "flags"]
n_records = n_alts = n_myh7 = 0
with OUT.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    for line in tabix.fetch(*REGION):
        parts = line.rstrip("\n").split("\t")
        chrom, pos, rsid, ref, alts, _, filt, info_text = parts[:8]
        pos = int(pos)
        info = {}
        for item in info_text.split(";"):
            if "=" in item:
                key, value = item.split("=", 1)
                info[key] = value
        def array(key):
            return info.get(key, "").split(",")
        ac, af, nhomalt = array("AC"), array("AF"), array("nhomalt")
        an = info.get("AN", "")
        vep_by_alt = {}
        for annotation in info.get("vep", "").split(","):
            values = annotation.split("|")
            if len(values) != len(vep_format):
                continue
            vep = dict(zip(vep_format, values))
            if vep.get("SYMBOL") != "MYH7":
                continue
            if vep.get("Feature") != MYH7_TRANSCRIPT:
                continue
            vep_by_alt.setdefault(vep.get("Allele"), []).append(vep)
        for alt_index, alt in enumerate(alts.split(",")):
            n_alts += 1
            veps = vep_by_alt.get(alt, [])
            # Retain the site and population counts even if canonical VEP is absent.
            vep = veps[0] if veps else {}
            if veps:
                n_myh7 += 1
            writer.writerow({
                "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "rsid": rsid,
                "filter": filt,
                "AC": ac[alt_index] if alt_index < len(ac) else "",
                "AN": an,
                "AF": af[alt_index] if alt_index < len(af) else "",
                "nhomalt": nhomalt[alt_index] if alt_index < len(nhomalt) else "",
                "vep_consequence": vep.get("Consequence", ""),
                "hgvsc": vep.get("HGVSc", ""),
                "hgvsp": vep.get("HGVSp", ""),
                "protein_position": vep.get("Protein_position", ""),
                "amino_acids": vep.get("Amino_acids", ""),
                "cds_position": vep.get("CDS_position", ""),
                "cadd_phred": info.get("cadd_phred", ""),
                "phylop": info.get("phylop", ""),
                "flags": vep.get("FLAGS", ""),
            })
        n_records += 1

summary = {
    "region_records": n_records,
    "region_alt_alleles": n_alts,
    "canonical_myh7_annotated_alleles": n_myh7,
    "chrom": MYH7_CHROM,
    "start": MYH7_START,
    "end": MYH7_END,
    "transcript": MYH7_TRANSCRIPT,
}
(OUT.parent / "gnomad_summary.json").write_text(json.dumps(summary, indent=2))
print(f"region records={n_records} alt alleles={n_alts} canonical MYH7 annotated alleles={n_myh7}")
print(f"wrote {OUT}")
