"""Coordinates and transcript identifiers parsed from downloaded public records."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"


def ensembl_gene(symbol):
    record = json.loads((RAW / f"ensembl_{symbol}.json").read_text())
    return {
        "chrom": str(record["seq_region_name"]),
        "start": int(record["start"]),
        "end": int(record["end"]),
        "strand": int(record["strand"]),
        "assembly": record["assembly_name"],
        "canonical_transcript": record["canonical_transcript"].split(".")[0],
        "ensembl_id": record["id"],
    }


MYH7 = ensembl_gene("MYH7")
MYH6 = ensembl_gene("MYH6")
MYH7_START = MYH7["start"]
MYH7_END = MYH7["end"]
MYH7_CHROM = MYH7["chrom"]
MYH7_TRANSCRIPT = MYH7["canonical_transcript"]

uniprot = json.loads((RAW / "P12883.json").read_text())
MOTOR_FEATURE = next(
    feature for feature in uniprot["features"]
    if feature["type"] == "Domain" and feature["description"] == "Myosin motor"
)
MOTOR_START = int(MOTOR_FEATURE["location"]["start"]["value"])
MOTOR_END = int(MOTOR_FEATURE["location"]["end"]["value"])
UNIPROT_LENGTH = int(uniprot["sequence"]["length"])
UNIPROT_ACCESSION = uniprot["primaryAccession"]
PROTEIN_NAME = uniprot["proteinDescription"]["recommendedName"]["fullName"]["value"]
BETA_ISOFORM_NAME = next(
    name["fullName"]["value"]
    for name in uniprot["proteinDescription"].get("alternativeNames", [])
    if "cardiac muscle beta isoform" in name["fullName"]["value"]
)
