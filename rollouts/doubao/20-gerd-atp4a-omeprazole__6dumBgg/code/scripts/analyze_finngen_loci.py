import json
import os
import sys
import time
import numpy as np
import pandas as pd
import pysam

PHENOTYPES = sys.argv[1:] or ["K11_REFLUX", "K11_GASTRODUOULC", "K11_GULC", "K11_DULC"]
LOCI = {
    "ATP4A": {"chrom": "19", "start": 35549339, "end": 35563658},
    "ATP4B": {"chrom": "13", "start": 113648804, "end": 113658198},
}
PAD = 500000
PROXIMAL_PAD = 50000
manifest = pd.read_csv("data/finngen_r12_manifest.tsv", sep="\t").set_index("phenocode")
summary_rows = []
all_frames = []
for phenotype in PHENOTYPES:
    local_path = f"data/finngen_R12_{phenotype}.gz"
    url = local_path if os.path.exists(local_path) else manifest.loc[phenotype, "path_https"]
    print("source", phenotype, url, flush=True)
    trait_name = manifest.loc[phenotype, "phenotype"]
    for gene, locus in LOCI.items():
        start = locus["start"] - PAD
        end = locus["end"] + PAD
        rows = []
        last_error = None
        for attempt in range(5):
            try:
                tabix = pysam.TabixFile(url)
                iterator = tabix.fetch(locus["chrom"], start, end)
                header = tabix.header[0].lstrip("#").split("\t")
                for line in iterator:
                    rows.append(dict(zip(header, line.split("\t"))))
                tabix.close()
                break
            except Exception as exc:
                last_error = exc
                print("retry", phenotype, gene, attempt + 1, type(exc).__name__, str(exc)[:120])
                time.sleep(2 + attempt)
        else:
            raise RuntimeError(f"failed {phenotype} {gene}: {last_error}")
        frame = pd.DataFrame(rows)
        if frame.empty:
            print("no rows", phenotype, gene)
            continue
        numeric = ["pos", "pval", "mlogp", "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"]
        for column in numeric:
            frame[column] = pd.to_numeric(frame[column], errors="coerce")
        frame["phenotype"] = phenotype
        frame["trait_name"] = trait_name
        frame["gene_locus"] = gene
        frame["z"] = frame.beta / frame.sebeta
        frame["proximal"] = (frame.pos >= locus["start"] - PROXIMAL_PAD) & (frame.pos <= locus["end"] + PROXIMAL_PAD)
        frame["variant"] = frame.chrom + ":" + frame.pos.astype(str) + ":" + frame.ref + ":" + frame.alt
        all_frames.append(frame)
        lead = frame.loc[frame.mlogp.idxmax()]
        proximal = frame[frame.proximal]
        proximal_lead = proximal.loc[proximal.mlogp.idxmax()]
        n = len(frame)
        summary_rows.append({
            "phenotype": phenotype,
            "trait_name": trait_name,
            "cases": int(manifest.loc[phenotype, "num_cases"]),
            "controls": int(manifest.loc[phenotype, "num_controls"]),
            "locus": gene,
            "window_start": start,
            "window_end": end,
            "n_variants": n,
            "bonferroni_p": 0.05 / n,
            "min_p": float(lead.pval),
            "lead_rsid": lead.rsids,
            "lead_variant": lead.variant,
            "lead_pos": int(lead.pos),
            "lead_beta": float(lead.beta),
            "lead_sebeta": float(lead.sebeta),
            "lead_af_alt": float(lead.af_alt),
            "lead_af_cases": float(lead.af_alt_cases),
            "lead_af_controls": float(lead.af_alt_controls),
            "n_p_lt_5e8": int((frame.pval < 5e-8).sum()),
            "n_p_lt_bonferroni": int((frame.pval < 0.05 / n).sum()),
            "n_proximal": len(proximal),
            "proximal_min_p": float(proximal_lead.pval),
            "proximal_lead_rsid": proximal_lead.rsids,
            "proximal_lead_variant": proximal_lead.variant,
            "proximal_lead_beta": float(proximal_lead.beta),
            "proximal_lead_sebeta": float(proximal_lead.sebeta),
        })
        print(phenotype, gene, "n", n, "min_p", f"{lead.pval:.4g}", lead.rsids, lead.variant,
              "prox_min", f"{proximal_lead.pval:.4g}", proximal_lead.rsids)
all_variants = pd.concat(all_frames, ignore_index=True)
all_variants.to_csv("analysis/results/finngen_atp4_loci_variants.tsv.gz", sep="\t", index=False, compression="gzip")
summary = pd.DataFrame(summary_rows)
summary.to_csv("analysis/results/finngen_atp4_loci_summary.tsv", sep="\t", index=False)
with open("analysis/results/finngen_atp4_loci_summary.json", "w") as handle:
    json.dump(summary_rows, handle, indent=2)
print("\nSUMMARY")
print(summary[["phenotype", "locus", "cases", "n_variants", "min_p", "lead_rsid", "lead_beta",
               "n_p_lt_5e8", "n_p_lt_bonferroni", "n_proximal", "proximal_min_p", "proximal_lead_rsid"]].to_string(index=False))
