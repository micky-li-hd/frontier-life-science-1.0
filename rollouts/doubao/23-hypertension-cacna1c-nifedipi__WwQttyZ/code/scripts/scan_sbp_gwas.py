#!/usr/bin/env python3
"""Scan the Evangelou SBP GWAS and extract the CACNA1C cis region (hg19)."""
import csv
import gzip
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

SOURCE = Path("data/raw/gwas/Evangelou_30224653_SBP.txt.gz")
OUTDIR = Path("analysis/tables")
OUTDIR.mkdir(parents=True, exist_ok=True)
# GRCh37 CACNA1C: chr12:2,079,952-2,802,108; TSS 2,079,952 on + strand.
LOCUS_START = 1_079_952
LOCUS_END = 3_079_952
WIDE_START = 1_000_000
WIDE_END = 3_200_000

locus_fields = ["chr", "pos", "marker", "a1", "a2", "freq_a1", "beta_mmHg",
                "se", "p", "n_total", "n_effective"]
locus_rows = []
significant_rows = []
bin_counts = Counter()
chr_counts = Counter()
p_threshold_counts = Counter()
z_sample = []
n_rows = 0
min_p = (1.0, None)
min_p_locus = (1.0, None)
sum_chisq = 0.0
sum_z = 0.0

with gzip.open(SOURCE, "rt") as handle:
    reader = csv.DictReader(handle, delimiter=" ")
    # The header is space-delimited but rows are whitespace-delimited.
    for raw in reader:
        if None in raw or raw.get("MarkerName") is None:
            continue
        marker = raw["MarkerName"]
        try:
            chrom, pos_text, variant_type = marker.split(":")[:3]
            pos = int(pos_text)
            beta = float(raw["Effect"])
            se = float(raw["StdErr"])
            pval = float(raw["P"])
            freq = float(raw["Freq1"])
            n_total = int(float(raw["TotalSampleSize"]))
            n_eff = float(raw["N_effective"])
        except Exception:
            # Fallback for repeated whitespace / DictReader quirks.
            fields = marker.split()
            if len(fields) < 9:
                continue
            try:
                chrom, pos_text, variant_type = fields[0].split(":")[:3]
                beta, se, pval, freq = map(float, [fields[4], fields[5], fields[6], fields[3]])
                n_total, n_eff = int(float(fields[7])), float(fields[8])
                raw = {"Allele1": fields[1], "Allele2": fields[2]}
            except Exception:
                continue
        n_rows += 1
        chr_counts[chrom] += 1
        z = beta / se if se > 0 else float("nan")
        if math.isfinite(z):
            sum_chisq += z * z
            sum_z += z
            if n_rows % 37 == 0:
                z_sample.append(z * z)
        if pval < min_p[0]:
            min_p = (pval, marker)
        for threshold in [5e-8, 1e-6, 1e-4, 0.001, 0.05]:
            if pval < threshold:
                p_threshold_counts[str(threshold)] += 1
        if pval < 5e-8:
            bin_counts[(chrom, pos // 1_000_000)] += 1
            if len(significant_rows) < 200000:
                significant_rows.append({
                    "chr": chrom, "pos": pos, "marker": marker,
                    "a1": raw["Allele1"].upper(), "a2": raw["Allele2"].upper(),
                    "beta": beta, "se": se, "p": pval, "freq_a1": freq,
                    "n_effective": n_eff,
                })
        if chrom == "12" and WIDE_START <= pos <= WIDE_END:
            row = {
                "chr": chrom, "pos": pos, "marker": marker,
                "a1": raw["Allele1"].upper(), "a2": raw["Allele2"].upper(),
                "freq_a1": freq, "beta_mmHg": beta, "se": se, "p": pval,
                "n_total": n_total, "n_effective": n_eff,
            }
            locus_rows.append(row)
            if LOCUS_START <= pos <= LOCUS_END and pval < min_p_locus[0]:
                min_p_locus = (pval, marker)

with (OUTDIR / "sbp_cacna1c_wide_hg19.tsv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=locus_fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(locus_rows)
with (OUTDIR / "sbp_genomewide_significant.tsv").open("w", newline="") as handle:
    fields = ["chr", "pos", "marker", "a1", "a2", "beta", "se", "p", "freq_a1", "n_effective"]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(significant_rows)

z_sample.sort()
median_chisq = z_sample[len(z_sample) // 2] if z_sample else None
# Median chi-square for 1 degree of freedom: lambda = median / 0.4549364.
lambda_gc_sampled = median_chisq / 0.4549364 if median_chisq else None
significant_bins = sorted(bin_counts.items(), key=lambda kv: -kv[1])
summary = {
    "source": str(SOURCE),
    "rows_parsed": n_rows,
    "chromosome_counts": dict(sorted(chr_counts.items(), key=lambda kv: (len(kv[0]), kv[0]))),
    "p_threshold_counts": dict(p_threshold_counts),
    "genome_min_p": min_p[0],
    "genome_min_marker": min_p[1],
    "genome_wide_significant_variants_saved": len(significant_rows),
    "genome_wide_significant_1mb_bins": len(bin_counts),
    "top_1mb_bins_by_significant_variant_count": [
        {"chr": chrom, "mb_bin": mb, "n_p5e8": count}
        for (chrom, mb), count in significant_bins[:20]
    ],
    "mean_chisq_all_parsed": sum_chisq / n_rows,
    "mean_z_all_parsed": sum_z / n_rows,
    "lambda_gc_from_every_37th_variant": lambda_gc_sampled,
    "cacna1c_tss_hg19": 2079952,
    "cacna1c_gene_end_hg19": 2802108,
    "cis_window_hg19": [LOCUS_START, LOCUS_END],
    "wide_extract_hg19": [WIDE_START, WIDE_END],
    "wide_rows": len(locus_rows),
    "min_p_in_cacna1c_cis_window": min_p_locus[0],
    "min_marker_in_cacna1c_cis_window": min_p_locus[1],
}
(OUTDIR / "sbp_gwas_scan_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
print("\nTop CACNA1C wide-region variants:")
for row in sorted(locus_rows, key=lambda x: x["p"])[:25]:
    print(row)
