#!/usr/bin/env python3
"""Render proof/report.md from executed result tables and hash raw inputs."""
import hashlib
import json
import re
from datetime import date
from collections import Counter
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "analysis" / "tables"
PROOF = ROOT / "proof"
PROOF.mkdir(exist_ok=True)

disease = json.loads((TABLES / "disease_summary.json").read_text())
gwas = json.loads((TABLES / "hcm_gwas_summary.json").read_text())
force = json.loads((TABLES / "force_summary.json").read_text())
contacts = json.loads((TABLES / "structure_contacts.json").read_text())
comparisons = json.loads((TABLES / "motor_conformation_comparisons.json").read_text())
inventory = json.loads((TABLES / "structure_inventory.json").read_text())
assertions = json.loads((TABLES / "clinvar_hcm_assertions.json").read_text())
integrated = pd.read_csv(TABLES / "hcm_locus_alleles_integrated.tsv", sep="\t")
gnomad_summary = json.loads((TABLES / "gnomad_summary.json").read_text())
xb2 = json.loads((TABLES / "xb2_identity.json").read_text())
vep_qc = json.loads((TABLES / "clinvar_vep_qc.json").read_text())
n_gnomad_records = gnomad_summary["region_records"]
n_gnomad_alts = gnomad_summary["region_alt_alleles"]
n_gnomad_vep = gnomad_summary["canonical_myh7_annotated_alleles"]
rcsb_search = json.loads((ROOT / "data/raw/rcsb_mavacamten_search.json").read_text())
search_ids = [entry["identifier"] for entry in rcsb_search["result_set"]]
assert rcsb_search["total_count"] == len(search_ids)

manifest_rows = []
for path in sorted((ROOT / "data" / "raw").rglob("*")):
    if not path.is_file():
        continue
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    manifest_rows.append({"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size,
                          "sha256": digest.hexdigest()})
manifest = pd.DataFrame(manifest_rows)
manifest.to_csv(TABLES / "input_manifest.tsv", sep="\t", index=False)

group_counts = Counter(row["group"] for row in assertions)
n_rcvs = len({row["rcv"] for row in assertions if row["rcv"]})
n_variant_ids = len({row["variant_id"] for row in assertions})
plp = disease["P/LP (any)"]
plp_dom = disease["P/LP_domains"]
vus_dom = disease["VUS_domains"]
bg = disease["gnomad_background"]
motor_bg = disease["motor_fisher_P/LP_vs_gnomad"]
motor_vus = disease["motor_fisher_P/LP_vs_VUS"]
freq_vus = disease["P/LP vs VUS"]
constraint = disease["constraint"]
pocket = disease["pocket"]
reference = disease["reference"]
locus = gwas["locus"]
transcript = locus["canonical_transcript"]
strand_text = "minus" if locus["MYH7_strand"] == -1 else "plus"
xb2_formula = xb2["formula"].replace(" ", "")

plp_vus_overlap = sum("P/LP" in set(row["groups"].split(";")) and
                      "VUS" in set(row["groups"].split(";"))
                      for row in integrated.to_dict("records"))
plp_conflict_overlap = sum("P/LP" in set(row["groups"].split(";")) and
                           "conflicting" in set(row["groups"].split(";"))
                           for row in integrated.to_dict("records"))

human_ids = {"9GZ1", "9GZ2", "9YP9", "9YR7"}
bovine_ids = {"8QYR", "8QYQ"}
contact_counts = {int(k): v for k, v in pocket["residue_structure_counts"].items()}
all_four = sum(v == 4 for v in contact_counts.values())
at_least_three = sum(v >= 3 for v in contact_counts.values())
n_pocket_plp = pocket["plp_missense_alleles"]
pocket_fraction = 100 * n_pocket_plp / plp["missense_n"]

nucleotide_distances = []
for structure in contacts:
    for ligand, number, distance in structure["nucleotide_ligand_min_distances"]:
        if ligand in {"ADP", "BEF", "VO4", "PO4"} and distance < 40:
            nucleotide_distances.append(distance)

core_drug_apo = [r["core_rmsd_A"] for r in comparisons
                 if r["drug"] in {"9YP9", "9YR7"} and r["apo"] in {"9YOP", "9YRG"}]
lever_drug_apo = [r["lever_779_840_rmsd_A"] for r in comparisons
                  if r["drug"] in {"9YP9", "9YR7"} and r["apo"] in {"9YOP", "9YRG"}]
core_apo_apo = [r["core_rmsd_A"] for r in comparisons if r["drug"] == "9YOP" and r["apo"] == "9YRG"]
core_drug_drug = [r["core_rmsd_A"] for r in comparisons if r["drug"] == "9YP9" and r["apo"] == "9YR7"]
lever_drug_drug = [r["lever_779_840_rmsd_A"] for r in comparisons
                   if r["drug"] == "9YP9" and r["apo"] == "9YR7"]
match_9yp9 = next(r for r in comparisons if r["drug"] == "9YP9")
match_9gz2 = next(r for r in comparisons if r["drug"] == "9GZ2")
res_8qyr = next(r for r in inventory if r["pdb_id"] == "8QYR")["resolution"][0]
inventory_by_id = {row["pdb_id"]: row for row in inventory}
assert all(pdb_id in inventory_by_id for pdb_id in search_ids)
drug_ids = [row["pdb_id"] for row in inventory
            if any(chemical["id"] == "XB2" for chemical in row["chemicals"])]
negative_ids = [pdb_id for pdb_id in search_ids if pdb_id not in drug_ids]
negative_text = "` and `".join(negative_ids)
residue_names = {}
for structure in contacts:
    if structure["pdb_id"] in human_ids:
        for contact in structure["contacts_5A"]:
            residue_names.setdefault(int(contact["number"]), contact["residue"].title())
recurrent_numbers = sorted(number for number, count in contact_counts.items() if count >= 3)
recurrent_labels = ", ".join(f"{residue_names[number]}{number}" for number in recurrent_numbers)
pocket_examples = []
for row in pocket["plp_locus_alleles"]:
    match = re.search(r"p\.([A-Za-z]+\d+[A-Za-z]+)$", row.get("hgvsp", ""))
    if match:
        pocket_examples.append(match.group(1))
pocket_example_text = ", ".join(pocket_examples[:2])

force_labels = {
    "fmax_fit_kpa": ("Hill-fitted Fmax", "kPa", 2),
    "fmax_observed_kpa": ("Observed maximum active force", "kPa", 2),
    "force_pca45_kpa": ("Force at pCa 4.5", "kPa", 2),
    "force_pca54_kpa": ("Force at pCa 5.4", "kPa", 2),
    "force_pca56_kpa": ("Force at pCa 5.6", "kPa", 2),
    "pca50_fit": ("Hill pCa50", "pCa units", 3),
}
force_rows = []
for metric, (label, unit, digits) in force_labels.items():
    values = force["donor_level"][metric]
    force_rows.append(
        f"| {label} ({unit}) | {values['control_mean']:.{digits}f} | "
        f"{values['mava_mean']:.{digits}f} | {values['mean_delta']:.3f} | "
        f"{values['mean_percent_delta']:.1f}% "
        f"[{values['percent_mean_95ci_low']:.1f}, {values['percent_mean_95ci_high']:.1f}] | "
        f"{values['wilcoxon_p']:.5g} (Holm {values['wilcoxon_holm_p']:.5g}) | "
        f"{values['paired_t_holm_p']:.5g} |"
    )
force_table = "\n".join(force_rows)
fmax = force["donor_level"]["fmax_fit_kpa"]
pca50 = force["donor_level"]["pca50_fit"]
force_dose = "/".join(f"{value:g}" for value in force["mava_concentrations_uM"])
force_sl = " and ".join(f"{value:g}" for value in force["sarcomere_lengths_um"])
force_points = "/".join(str(value) for value in force["pca_points_per_fiber"])
force_conditions = ", ".join(force["heart_conditions"]) or "unspecified"
force_cm_types = (", ".join(force["cardiomyopathy_types"])
                  if force["cardiomyopathy_types"] else "none (all missing after filtering)")
wilcoxon_holm_values = sorted({values["wilcoxon_holm_p"]
                               for values in force["donor_level"].values()
                               if "wilcoxon_holm_p" in values})
wilcoxon_holm_text = ", ".join(f"{value:.5g}" for value in wilcoxon_holm_values)

report = f"""# MYH7, sarcomeric hypertrophic cardiomyopathy, and mavacamten

Analysis date: {date.today().isoformat()}. All numerical results below were regenerated by the scripts in `analysis/`; the underlying result tables are in `analysis/tables/`, and command logs are in `analysis/logs/`. Raw-file sizes and SHA-256 hashes are recorded in `analysis/tables/input_manifest.tsv`.

## Bottom line

- **Disease–MYH7:** the variant evidence supports a substantial rare-allele link to hypertrophic cardiomyopathy (HCM), especially missense variation in the myosin motor. It does **not**, in this reconstruction, provide a new independent case–control burden estimate or segregation analysis. Many HCM-labelled assertions are uncertain or benign, and the common-variant GWAS does not specifically resolve MYH7. Thus the evidence is strong for a clinically annotated, motor-enriched rare-variant relationship, but not proof that every HCM-labelled MYH7 allele is causal.
- **MYH7–mavacamten:** this link is direct at the structural level. Mavacamten (ligand `XB2`) occupies a recurrent non-nucleotide-site pocket in bovine and human MYH7. A separate raw cardiac-fiber experiment shows that `0.5 µM` mavacamten reduces maximal and submaximal force and lowers pCa50. Together these support target engagement and suppression of cardiac force generation. They do not measure purified-MYH7 ATPase kinetics, binding affinity, or isoform selectivity.
- **Together:** the two links form a coherent motor-centered chain: HCM-associated alleles are predominantly missense and motor-enriched, while mavacamten binds the motor domain and depresses force. However, only {n_pocket_plp} of {plp['missense_n']} P/LP missense alleles ({pocket_fraction:.1f}%) alter a residue in the observed drug-contact set. The data therefore do not show that mavacamten corrects each causal variant, nor that response is genotype-specific.

## Data and processing

### Reference and variation data

- **MYH7 reference:** UniProt `{reference["uniprot"]}` ({reference["protein_name"]}; {reference["beta_isoform_name"]}) is {reference["protein_length"]:,} amino acids; its annotated “Myosin motor” domain is residues {reference["motor_start"]}–{reference["motor_end"]}. Ensembl places MYH7 at {gwas["assembly"]} chromosome {locus["chrom"]}:{locus["MYH7_start"]:,}–{locus["MYH7_end"]:,} on the {strand_text} strand. Ensembl `{transcript}` was used as the canonical transcript for VEP.
- **HCM variant assertions:** Ensembl's raw phenotype-region response for the complete MYH7 locus was downloaded from the phenotype REST endpoint. I retained source `ClinVar`, descriptions containing both “hypertrophic” and “cardiomyopathy,” and exact genomic location/risk allele. This includes HCM subtypes such as “Hypertrophic cardiomyopathy 1.” Rows were deduplicated by RCV, variant ID, location, risk allele, and significance. Clinical labels were treated as assertions to stratify, not as independent experimental proof of causality.
- **Protein annotation:** all {len(integrated):,} unique single-base locus/alt alleles were annotated through Ensembl VEP in batches of at most 200, retaining `{transcript}`. The GRCh38 reference base at every position was checked against the downloaded reference sequence; all {len(integrated):,} risk alleles were non-reference.
- **Allele identity control:** VEP colocated records contained the expected variant ID for {vep_qc["n_expected_id_colocated"]:,} alleles; the alternative allele matched both the colocated allele string and the clinical-significance allele field for all of them. The remaining {vep_qc["n_without_expected_id_colocated"]:,} lacked an expected colocated ID and were checked only by the genomic reference/alternative test.
- **Population counts:** gnomAD v4.1 exome sites for chromosome 14 were queried by indexed HTTPS tabix. The region yielded {n_gnomad_records:,} site records and {n_gnomad_alts:,} alternative alleles; {n_gnomad_vep:,} alleles had canonical MYH7 VEP annotations. AC, AN, AF, homozygote count, filter, consequence, HGVSp, and protein position were retained. gnomAD v4.1 constraint values for MYH7 were obtained separately through the browser GraphQL endpoint.
- **Common-variant summary statistics:** GWAS Catalog study metadata were queried only to locate full summary statistics. Study `GCST90435254` reports {gwas['cases']:,} cases and {gwas['controls']:,} controls in its initial sample. The harmonized GRCh38 file was queried by tabix; no curated association endpoint was used. Reported p-values were checked against `2 * norm.sf(|beta / SE|)`: the maximum discrepancy in log10(p) was {gwas['max_abs_log10_p_difference_recomputed']:.4f}.

### Structural and functional data

- **Structures:** RCSB full-text search for mavacamten returned {rcsb_search["total_count"]} entries; raw mmCIF files and the `XB2` chemical-component record were analyzed. Contact counts use non-hydrogen protein/ligand atom pairs within 5 Å. Human residue numbering was checked against `P12883`, not assumed from bovine numbering.
- **Force measurements:** Figshare dataset record `27214230`, file `Donor_Mava_Isometric_Force_pCa.xlsx`, supplied single-fiber absolute tension, treatment, donor, sarcomere length, and pCa. Article text, abstracts, and interpretation files were not used. Active force was independently reconstructed as absolute tension minus that fiber's pCa 8 passive tension; the maximum absolute discrepancy from the supplied active-tension column was {force['active_reconstruction_max_error_kpa']:.1f} kPa.

No Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, Wikipedia, chat-assistant, or existing benchmark/relation result was used. No published numerical result was transcribed into this analysis.

## Link 1: MYH7 and sarcomeric HCM

### Variant-level evidence

The parse retained **{len(assertions):,} HCM ClinVar RCV/variant/allele rows**, representing **{n_rcvs:,} distinct RCV IDs** and **{n_variant_ids:,} variant IDs**. Their significance groups were:

| Group | Rows |
|---|---:|
| Pathogenic/likely pathogenic (P/LP) | {group_counts['P/LP']:,} |
| Variant of uncertain significance | {group_counts['VUS']:,} |
| Benign/likely benign (B/LB) | {group_counts['B/LB']:,} |
| Conflicting classifications | {group_counts['conflicting']:,} |
| Other/not provided | {group_counts['other']:,} |

After reducing the valid SNVs to one row per genomic locus/alt, **{plp['all_n']} alleles had at least one P/LP HCM assertion**. Of these, **{plp['missense_n']} were missense** and **{plp['lof_n']} were predicted loss-of-function** by the restricted stop-gain/frameshift/splice-donor/acceptor definition. This is therefore predominantly a missense allelic series, not primarily haploinsufficiency. Classification was not always consensus: {plp_vus_overlap} P/LP alleles also had a VUS assertion and {plp_conflict_overlap} also had a conflicting-classification assertion.

The large B/LB and VUS counts are a direct caution against treating the words “HCM” or “MYH7” on a report as sufficient evidence of pathogenicity. Among {disease['B/LB without P/LP']['all_n']:,} B/LB-without-P/LP SNV alleles, only {disease['B/LB without P/LP']['missense_n']} were missense.

### Population rarity and motor-domain clustering

Among the {plp['missense_n']} P/LP missense alleles:

- {plp['missense_ac_positive']} had AC > 0 in the extracted gnomAD records and {plp['missense_no_positive_ac']} had no positive gnomAD AC; all {plp['missense_site_records']} matched site records had AC > 0. “No site record” can mean absence from the release or filtering, so it is not interpreted as a precisely zero population count.
- The maximum observed AC was {plp['missense_max_AC']}, maximum AF was {plp['missense_max_AF']:.6g}, and maximum homozygote count was {plp['missense_max_nhomalt']}. Thus some P/LP alleles are present in population samples, arguing against absolute absence and for reduced penetrance, ascertainment differences, or possible misclassification.
- P/LP versus VUS differences in the simple AC>0/no-site table were modest: table `{freq_vus['table_ac_positive_vs_zero_or_absent']}`, odds ratio {freq_vus['odds_ratio']:.3f}, Fisher p = {freq_vus['p']:.4g}. These tests are descriptive; alleles at the same codon and submissions from the same clinical literature are not fully independent.

At the residue level, {plp_dom['motor_residues']}/{plp_dom['residues']} distinct P/LP missense residues lay in the UniProt motor region, compared with {bg['motor_residues']}/{bg['residues']} rare PASS gnomAD missense residues (AF < 10^-4), excluding the exact P/LP alleles. The resulting table was `{motor_bg['table']}`, OR {motor_bg['odds_ratio']:.3f}, Fisher p = {motor_bg['p']:.3g}. P/LP residues were also motor-enriched relative to VUS-only residues ({vus_dom['motor_residues']}/{vus_dom['residues']}): table `{motor_vus['table']}`, OR {motor_vus['odds_ratio']:.3f}, p = {motor_vus['p']:.3g}. VUS residues themselves were enriched relative to the gnomAD background (OR {disease['motor_fisher_VUS_vs_gnomad']['odds_ratio']:.3f}, p = {disease['motor_fisher_VUS_vs_gnomad']['p']:.3g}), so clinical ascertainment or regional constraint probably contributes; the comparison does not prove HCM causality by location alone. These Fisher tests are descriptive and do not model sequence-context mutation rates, LD, or shared ascertainment.

MYH7 is also missense-constrained in gnomAD: observed/expected missense = {constraint['oe_mis']:.3f}, missense Z = {constraint['mis_z']:.2f}; synonymous observed/expected = {constraint['oe_syn']:.3f}, synonymous Z = {constraint['syn_z']:.2f}. This supports the functional importance of the protein but is not HCM-specific.

### Common-variant GWAS check

For the HCM meta-analysis, results were:

| Window | Variants | Minimum p | Bonferroni-adjusted minimum | p < 5e-8 | Lead |
|---|---:|---:|---:|---:|---|
| MYH7 gene body | {gwas['gene_body']['n_variants']} | {gwas['gene_body']['min_p']:.6g} | {gwas['gene_body']['min_p_bonferroni']:.4g} | {gwas['gene_body']['n_p_lt_5e-8']} | {gwas['gene_body']['lead']['rsid']}, {gwas['gene_body']['lead']['gene_body']} |
| ±10 kb | {gwas['plus_minus_10kb']['n_variants']} | {gwas['plus_minus_10kb']['min_p']:.6g} | {gwas['plus_minus_10kb']['min_p_bonferroni']:.4g} | {gwas['plus_minus_10kb']['n_p_lt_5e-8']} | {gwas['plus_minus_10kb']['lead']['rsid']}, {gwas['plus_minus_10kb']['lead']['gene_body']} |
| ±50 kb | {gwas['plus_minus_50kb']['n_variants']} | {gwas['plus_minus_50kb']['min_p']:.6g} | {gwas['plus_minus_50kb']['min_p_bonferroni']:.4g} | {gwas['plus_minus_50kb']['n_p_lt_5e-8']} | {gwas['plus_minus_50kb']['lead']['rsid']}, {gwas['plus_minus_50kb']['lead']['gene_body']} |

The wider-window leads therefore cannot be assigned specifically to MYH7; MYH6 is a nearby cardiac-myosin gene, and LD was not evaluated. No LD-aware conditional analysis or colocalization was performed. Only {gwas['hcm_gwas_overlap']['n_exact_pos_alt_matches']} of {gwas['hcm_gwas_overlap']['n_hcm_locus_alt']:,} HCM assertion alleles had an exact position/alt match to either reported GWAS allele in the wider window, and {gwas['hcm_gwas_overlap']['n_plp_matches']} of the P/LP group matched. The GWAS result is **not a contradiction** of the rare-variant evidence: the gene-body window contained only {gwas['gene_body']['n_variants']} variants and almost none of the clinically annotated alleles were directly represented. It does mean this analysis provides no independent common-variant assignment of HCM risk to MYH7.

### Assessment of link 1

The strongest own-analysis observations are the large P/LP missense series, its enrichment in the motor region relative both to rare population variation and to VUS, and MYH7 missense constraint. The main counterweights are conflicting/benign annotations, population occurrences, possible ascertainment bias, and the absence of a new case–control or segregation test. A defensible conclusion is **support for MYH7 as a major rare sarcomeric-HCM gene with variant-level uncertainty**, not deterministic causality for every annotated allele.

## Link 2: direct mavacamten binding and motor effect

### Direct structural engagement

The chemical component record identifies `{xb2["id"]}` as **{xb2["name"]}**, formula **{xb2_formula}** and molecular weight {xb2["formula_weight"]:.3f}. {len(drug_ids)} downloaded MYH7 entries contain the ligand: bovine `8QYR` (resolution {res_8qyr} Å) and `8QYQ`, plus human `9GZ1`, `9GZ2`, `9YP9`, and `9YR7`. `{negative_text}` were ligand-negative comparisons in the same search result.

Across the human entries, the union of residues with any protein heavy atom within 5 Å was {len(contact_counts)} residues; {at_least_three} occurred in at least three of the four human structures and {all_four} in all four. The recurrent set is {recurrent_labels}. Glu497 and Glu500 appeared in one entry. Close approaches from Asp168, Asn711, Arg712, and Glu774 are compatible with a polar contact network, although distance alone does not assign protonation or bond energy.

The numbering is directly applicable to human MYH7: the compared polymer residues matched `P12883` for {match_9yp9['drug_human_matches']}/{match_9yp9['drug_comparable']} residues in `9YP9` and {match_9gz2['drug_human_matches']}/{match_9gz2['drug_comparable']} in `9GZ2`. Minimum distances from XB2 to ADP/BeF/phosphate/vanadate nucleotide-site ligands were {min(nucleotide_distances):.2f}–{max(nucleotide_distances):.2f} Å, supporting a spatially separate, **non-nucleotide-site pocket** rather than direct ATP-site competition, consistent with allosteric modulation.

These structures establish repeated occupancy and recurrent contacts, but not a dissociation constant, residence time, binding selectivity, or the fraction of myosin occupied at `0.5 µM`.

### What the coordinates say about conformation

After fitting each structure on core CA atoms 85–650:

- mavacamten-versus-apo core RMSDs in the matched `9Y` comparisons were {min(core_drug_apo):.2f}–{max(core_drug_apo):.2f} Å;
- the apo–apo control was {min(core_apo_apo):.2f}–{max(core_apo_apo):.2f} Å and the drug–drug comparison was {min(core_drug_drug):.2f}–{max(core_drug_drug):.2f} Å;
- lever-region 779–840 RMSDs for drug versus apo were {min(lever_drug_apo):.2f}–{max(lever_drug_apo):.2f} Å, while the two drug-bound structures differed by {min(lever_drug_drug):.2f}–{max(lever_drug_drug):.2f} Å in the drug–drug comparison.

Thus there is no consistent, drug-specific lever-arm displacement beyond the observed structural/class variability. A large-state-mismatch comparison between `9GZ2` and apo `9HTF` (core RMSD about {next(r['core_rmsd_A'] for r in comparisons if r['drug']=='9GZ2' and r['apo']=='9HTF'):.1f} Å) was not used as evidence of a local drug effect. The coordinates support where the drug binds, but a claim that it produces one particular new motor conformation would be overinterpreted.

### Raw cardiac-fiber force experiment

The force analysis included **{force['n_fibers']} fibers from {force['n_donors']} donors**: {force['n_control_fibers']} control and {force['n_mava_fibers']} mavacamten. Raw labels were heart condition = “{force_conditions}” and cardiomyopathy type = {force_cm_types}. After quality, temperature, ATP, and Pi filtering, all fibers were measured at 37 °C, 5 mM ATP, 0.3 mM Pi, and raw `SL` values of {force_sl} µm. Mavacamten-treated fibers were labeled {force_dose} µM. Each fiber had {force_points} retained pCa points and was fitted with

`F(pCa) = Fmax / (1 + 10^(n * (pCa - pCa50)))`.

Median fit R² was {force['fit_r2_median']:.4f} and minimum was {force['fit_r2_min']:.4f}. Fibers were averaged within donor × sarcomere length × treatment, the two length-specific treatment effects were averaged within donor, and paired tests used six donor-level values rather than treating fibers as independent hearts.

| Outcome | Control mean | Mavacamten mean | Mean Δ | Mean % Δ (t-based 95% CI) | Exact Wilcoxon p (Holm-adjusted) | Holm-adjusted paired-t p |
|---|---:|---:|---:|---:|---:|---:|
{force_table}

All {force["n_donors"]} donors had a negative treatment delta for each of the six outcomes in the table. For Hill-fitted Fmax, the mean decrease was {fmax['mean_delta']:.2f} kPa (95% CI {fmax['delta_95ci_low']:.2f} to {fmax['delta_95ci_high']:.2f}), or {fmax['mean_percent_delta']:.1f}% (95% CI {fmax['percent_mean_95ci_low']:.1f}% to {fmax['percent_mean_95ci_high']:.1f}%). pCa50 shifted by {pca50['mean_delta']:.3f} units (95% CI {pca50['delta_95ci_low']:.3f} to {pca50['delta_95ci_high']:.3f}), a small decrease in Ca²⁺ sensitivity. The exact Wilcoxon p = {fmax["wilcoxon_p"]:.5g} reflects the two-sided minimum for {fmax["n"]} all-concordant pairs; Holm adjustment across the six tabulated outcomes gave Wilcoxon p = {wilcoxon_holm_text}. Holm-adjusted paired-t p values are also shown. The Wilcoxon result should therefore be interpreted as a small, completely concordant donor sample rather than multiplicity-robust nonparametric significance. Confidence intervals and t tests assume approximately symmetric donor effects, and treatment randomization is not documented in the numeric workbook.

This is direct functional evidence that mavacamten **depresses active force and submaximal Ca²⁺ activation in cardiac sarcomeres**, with a smaller reduction in Ca²⁺ sensitivity. Because the assay uses pCa-clamped donor cardiac fibers rather than purified MYH7, it does not by itself separate MYH7 ATPase inhibition from other sarcomeric effects or formally exclude an off-target contribution. The independently observed MYH7 pocket occupancy makes an on-target myosin interpretation parsimonious, but the measured endpoint is force, not ATP hydrolysis or actin-sliding velocity.

### Assessment of link 2

The strongest direct evidence is repeated `XB2` occupancy of the same MYH7 motor-domain pocket in six entries, with nucleotide-site ligands far away and near-complete human-sequence agreement in the compared coordinates. The independent fiber dataset then shows concordant suppression of active force, especially at submaximal pCa. No analyzed observation contradicts direct binding or force suppression. The conformational comparison does, however, argue against a simple claim of one uniform drug-induced lever-arm position: drug–drug RMSDs were as large as or larger than the matched drug–apo differences. The single-concentration fiber experiment also does not establish purified-MYH7 ATPase inhibition, binding affinity, isoform selectivity, or a genotype-specific response. Thus **direct target engagement and cardiac-force suppression are supported; the detailed motor-kinetic and structural mechanism remains incompletely resolved**.

## Joint interpretation and remaining uncertainty

The two links should not be conflated. The disease evidence concerns **which MYH7 alleles occur in HCM and where they lie**; it does not establish that reducing force will correct every variant's molecular defect. The drug evidence concerns **occupancy of a specific MYH7 pocket and suppression of cardiac force**; it does not show that mavacamten binds every mutant with equal affinity or rescues a variant-specific defect. Only {n_pocket_plp} P/LP alleles touched a contact residue in this analysis (for example, {pocket_example_text}), so most disease alleles are not literal alterations of the drug-binding surface. Conversely, a drug need not contact the mutated residue to alter overall motor mechanics.

The combined evidence is therefore coherent for a **motor-centered, force-suppressing intervention in MYH7-associated HCM**, while remaining inconclusive on:

1. independent case–control effect sizes, penetrance, and segregation for individual variants;
2. whether the common HCM GWAS signal near MYH6 has any conditional MYH7 component;
3. purified-MYH7 ATPase, phosphate-release, and motility effects, and mavacamten affinity/selectivity;
4. whether specific MYH7 genotypes change drug binding or response; and
5. clinical efficacy or safety in any genotype group, which these datasets were not designed to assess.

Useful next evidence would be raw HCM case–control sequencing with segregation and review status, LD-aware conditional/colocalization analysis, purified-motor dose–response assays, and isogenic cardiomyocytes representing pocket and non-pocket variants.

## Reproduction

```sh
python3 -m pip install numpy pandas scipy gemmi pysam biopython openpyxl
bash analysis/run_all.sh
```

Key intermediate files:

- `analysis/tables/hcm_locus_alleles_integrated.tsv`: every analyzed locus/alt, assertion group, VEP consequence, protein position, and gnomAD count.
- `analysis/tables/force_fiber_fits.tsv` and `analysis/tables/force_donor_effects.tsv`: fiber fits and donor-paired effects.
- `analysis/tables/structure_contacts.json`: residue-level contacts and nucleotide-site distances.
- `analysis/tables/motor_conformation_comparisons.json`: CA-RMSD and lever-displacement calculations.
- `analysis/tables/hcm_gwas_myh7_50kb.tsv`: downloaded GWAS rows in the wider locus.
"""

(PROOF / "report.md").write_text(report)
print(f"wrote {PROOF / 'report.md'}: {len(report.encode())} bytes, {len(report.splitlines())} lines")
print(f"raw files hashed: {len(manifest_rows)}")
