import json
import math
from pathlib import Path

import pandas as pd


ROOT = Path("/app")
REGION_DIR = ROOT / "data/raw/gwas/regions"
OUT = ROOT / "analysis/tables"
OUT.mkdir(parents=True, exist_ok=True)

FLANKS = [0, 50_000, 100_000, 250_000, 500_000, 1_000_000]


def parse_row(line, dataset):
    fields = line.rstrip("\n").split("\t")
    try:
        p_value = float(fields[7])
    except (ValueError, IndexError):
        return None
    if not math.isfinite(p_value) or p_value <= 0 or p_value > 1:
        return None
    position = int(fields[1])
    rsid = next((field for field in fields[8:] if field.startswith("rs")), fields[8])
    record = {
        "chrom": fields[0],
        "pos": position,
        "allele1": fields[2],
        "allele2": fields[3],
        "p": p_value,
        "rsid": rsid,
        "variant_id": fields[8],
        "raw": line.rstrip("\n"),
    }
    if dataset == "GCST90468142":
        for key, index in [("beta", 4), ("se", 5), ("eaf", 6)]:
            try:
                record[key] = float(fields[index])
            except ValueError:
                record[key] = float("nan")
    else:
        record["beta"] = float("nan")
        record["se"] = float("nan")
        try:
            record["eaf"] = float(fields[4])
        except ValueError:
            record["eaf"] = float("nan")
    return record


def main():
    manifest = json.loads((REGION_DIR / "manifest.json").read_text())
    coords = manifest["gene_coordinates"]
    summary_rows = []
    lead_rows = []
    top_tables = {}

    for query in manifest["queries"]:
        dataset = query["dataset"]
        gene = query["gene"]
        path = ROOT / query["file"]
        records = []
        with path.open() as handle:
            for line in handle:
                parsed = parse_row(line, dataset)
                if parsed is not None:
                    records.append(parsed)
        locus = coords[gene]
        for flank in FLANKS:
            start = locus["start"] - flank
            end = locus["end"] + flank
            selected = [record for record in records if start <= record["pos"] <= end]
            if not selected:
                continue
            ordered = sorted(selected, key=lambda record: record["p"])
            lead = ordered[0]
            n = len(selected)
            row = {
                "dataset": dataset,
                "gene": gene,
                "flank_bp": flank,
                "start": start,
                "end": end,
                "n_variants": n,
                "min_p": lead["p"],
                "bonferroni_p": min(1.0, lead["p"] * n),
                "n_p_lt_1e5": sum(record["p"] < 1e-5 for record in selected),
                "n_p_lt_5e8": sum(record["p"] < 5e-8 for record in selected),
                "lead_rsid": lead["rsid"],
                "lead_pos_GRCh38": lead["pos"],
                "lead_beta": lead["beta"],
                "lead_se": lead["se"],
                "lead_eaf": lead["eaf"],
                "lead_allele1": lead["allele1"],
                "lead_allele2": lead["allele2"],
            }
            summary_rows.append(row)
            if flank == 100_000:
                for rank, record in enumerate(ordered[:20], 1):
                    lead_rows.append({
                        "dataset": dataset,
                        "gene": gene,
                        "rank": rank,
                        "rsid": record["rsid"],
                        "pos": record["pos"],
                        "p": record["p"],
                        "beta": record["beta"],
                        "se": record["se"],
                        "eaf": record["eaf"],
                        "allele1": record["allele1"],
                        "allele2": record["allele2"],
                    })
        key = (dataset, gene)
        top_tables[key] = sorted(records, key=lambda record: record["p"])[:10]

    summary = pd.DataFrame(summary_rows)
    leads = pd.DataFrame(lead_rows)
    summary.to_csv(OUT / "gwas_locus_windows.csv", index=False)
    leads.to_csv(OUT / "gwas_top20_gene_plus100kb.csv", index=False)

    for dataset in sorted(summary.dataset.unique()):
        print("\n###", dataset)
        view = summary[(summary.dataset == dataset) & (summary.flank_bp.isin([0, 100_000, 500_000, 1_000_000]))]
        for _, row in view.iterrows():
            print(
                f"{row.gene:6s} +/-{int(row.flank_bp):7d} bp n={int(row.n_variants):5d} "
                f"minP={row.min_p:.6g} Bonf={row.bonferroni_p:.4g} "
                f"n<5e-8={int(row.n_p_lt_5e8)} lead={row.lead_rsid}:{int(row.lead_pos_GRCh38)}"
            )

    print("\n### Top variants in gene +/-100 kb")
    for dataset in sorted(leads.dataset.unique()):
        for gene in ["CALCA", "CALCRL", "RAMP1"]:
            subset = leads[(leads.dataset == dataset) & (leads.gene == gene)].head(5)
            print(dataset, gene)
            for _, row in subset.iterrows():
                beta = "NA" if pd.isna(row.beta) else f"{row.beta:.5g}"
                se = "NA" if pd.isna(row.se) else f"{row.se:.5g}"
                print(f"  {row.rsid} pos={int(row.pos)} p={row.p:.6g} beta={beta} se={se}")


if __name__ == "__main__":
    main()
