# ATP4A/ATP4B in PUD/GERD and omeprazole: evidence reconstruction

## Bottom line

The chain is **not closed at the molecular level** with the data analyzed here.

| Link | Evidence produced | Strength |
|---|---|---|
| `ATP4A/ATP4B` are gastric/parietal-enriched products | GTEx tissue and sample expression, plus human gastric single-cell RNA counts | **Association and independent convergence on localization/cell co-occurrence** |
| Pump is the common terminal step for histamine, gastrin and acetylcholine | Receptor transcripts occur in some `ATP4A/B`-high cells, but no secretagogue-specific acid-output or pump-loss experiment was performed | **Architectural plausibility only; functional convergence untested** |
| `ATP4A/ATP4B` cause PUD or GERD | Atrophy-associated expression loss and two FinnGen locus scans; no direct PUD/GERD lesion analysis or causal genetic analysis | **Weak/inconclusive association; no correction-surviving locus association** |
| Omeprazole lowers gastric acidity | Randomized, placebo-controlled, three-period crossover trial with objective intragastric pH measurement | **Perturbation with controls; supports a causal organ-level pH effect under the trial conditions** |
| Omeprazole directly inhibits gastric ATP4A/ATP4B and that inhibition mediates the pH effect | No own enzyme-kinetics, binding, covalent-occupancy, chemoproteomic, or genetic-rescue measurement | **Direct measurement absent; causal mediation unproven** |

Thus the strongest defensible statements are: (i) `ATP4A` and `ATP4B` are highly stomach-enriched and co-detected in a subset of gastric cells that also express acid-secretory machinery; (ii) omeprazole increased intragastric pH in a randomized placebo-controlled human crossover study; and (iii) the specific claims that the pump is the necessary common downstream step of all three secretagogues and that omeprazole's pH effect is mediated by direct `ATP4A/B` inhibition remain open.

## Data, processing and controls

All paths below are relative to `/app`. Exact machine-readable outputs are in `analysis/results/`; scripts and logs are in `analysis/scripts/` and `analysis/logs/`.

### Target and drug identity

- UniProt identity records: `ATP4A` = `P20648`, 1,035 aa; `ATP4B` = `P51164`, 291 aa.
- Ensembl GRCh38 records: `ATP4A` = `ENSG00000105675`, chr19:35,549,339–35,563,658; `ATP4B` = `ENSG00000186009`, chr13:113,648,804–113,658,198.
- PubChem CID 4594 for omeprazole: formula `C17H19N3O3S`, molecular weight 345.4, InChIKey `SUBDBMMJDZJVOS-UHFFFAOYSA-N`. The SDF and property record were used for identity only.

Output: `analysis/results/identity_checks.json`. These identity checks were not treated as evidence of a drug-target interaction.

### GTEx bulk expression

I used the GTEx v8 median-gene TPM matrix (54 tissues) and the sample-level stomach, gastroesophageal-junction and esophageal-mucosa TPM matrices. The median matrix contained 54 tissue columns. Sample sizes after reading the matrices were 360 stomach, 376 gastroesophageal-junction and 556 esophageal-mucosa samples. Ten preselected genes were extracted (`ATP4A`, `ATP4B`, `HRH2`, `CCKBR`, `CHRM3`, `KCNQ1`, `KCNE2`, `PGA5`, `PGC`, `MUC6`). I calculated tissue ranks, sample medians/IQRs, fractions above 1 TPM, and Spearman correlations with `ATP4A` across the 360 stomach samples. No covariate adjustment, deconvolution, or causal mediation analysis was applied.

Scripts: `analysis/scripts/analyze_gtex.py` and `analysis/scripts/analyze_gtex_samples.py`. Outputs include `gtex_summary.json`, `gtex_tissue_specificity.tsv`, `gtex_sample_distributions.tsv`, and `gtex_stomach_correlations.tsv`.

### Human gastric single-cell RNA

I downloaded the six raw 10x HDF5 feature-barcode matrices for GEO `GSE263018`: two donors, with antrum, body and fundus samples from each. Sample-to-region mapping was `GSM8183356` antrum, `GSM8183357` body, `GSM8183358` fundus, `GSM8183359` antrum, `GSM8183360` body and `GSM8183361` fundus.

Cells were retained if they had at least 500 UMIs, at least 200 nonzero gene entries, and a mitochondrial-UMI fraction no greater than 20%. Counts for the selected genes were then extracted. The main groups were:

- any `ATP4A` count > 0;
- both `ATP4A` and `ATP4B` counts > 0;
- “high” double-positive: `ATP4A >= 2` and `ATP4B >= 2`;
- zero-count comparator: `ATP4A = 0` and `ATP4B = 0`.

This was a count-based co-detection analysis, not a clustered cell-type atlas. No doublet removal, ambient-RNA correction, batch integration, imputation, or differential-expression model was used. Detection fractions can therefore be affected by dropout, ambient RNA, library depth and doublets. The zero-count comparator was not purified or proven epithelial, despite the internal group label `other_epithelial` in the first script.

Scripts: `analysis/scripts/analyze_scrna.py` and `analysis/scripts/summarize_key_evidence.py`. Outputs: `scrna_sample_cell_counts.tsv`, `scrna_group_statistics.tsv`, `scrna_pooled_detection.tsv`, `scrna_patient_detection.tsv`, and `scrna_selected_cell_counts.tsv.gz`.

### Gastric disease-state microarray

GEO `GSE27411` was analyzed from its series matrix and GPL6255 annotation (Illumina humanRef-8 v2.0). The series contained 18 samples; I used the nine corpus samples, three each from non-infected, `H. pylori`-infected and atrophy groups. Probe-to-gene mapping used the downloaded platform annotation. The values are the series' normalized log2 expression values. For each of five one-probe genes (`ATP4A`, `ATP4B`, `HRH2`, `CCKBR`, `CHRM3`), I compared infected versus non-infected and atrophy versus non-infected using two-sided Welch t-tests. Benjamini–Hochberg adjustment was applied across the five evaluable genes within each comparison. ANOVA p-values were also computed but were not used for the causal interpretation.

Script: `analysis/scripts/analyze_gse27411.py`. Outputs: `gse27411_group_summary.tsv`, `gse27411_tests.tsv`, `gse27411_target_expression_long.tsv`, and `gse27411_sample_metadata.tsv`.

### FinnGen R12 summary statistics

I downloaded raw FinnGen R12 summary statistics for `K11_REFLUX` (Gastro-oesophageal reflux disease; 36,025 cases and 423,785 controls) and `K11_GASTRODUOULC` (Gastroduodenal ulcer; 12,074 cases and 423,785 controls). Both gzip files passed `gzip -t`, and tabix queries were run locally with their `.tbi` indexes.

For each gene I extracted ±500 kb around the Ensembl GRCh38 gene span and a proximal ±50 kb interval. I counted variants and tested whether any p-value was below `5e-8` or the within-window Bonferroni threshold `0.05/n`. No imputation-quality filtering, conditional analysis, fine-mapping, colocalization, or Mendelian randomization was performed; the downloaded summary columns did not include an INFO field. As a coordinate spot check, Ensembl mappings for `rs2733738` and `rs566626717` matched the analyzed GRCh38 positions chr19:35,554,601 and chr13:113,612,989.

Script: `analysis/scripts/analyze_finngen_loci.py`. Outputs: `finngen_atp4_loci_summary.tsv`, `finngen_atp4_loci_summary.json`, `finngen_atp4_loci_variants.tsv.gz`, and `finngen_build_spotcheck.json`.

### ClinicalTrials.gov pH outcomes

I retrieved 192 omeprazole studies with posted results through the ClinicalTrials.gov API v2 and extracted 34 outcome records mentioning gastric/intragastric pH or related acid measures. I selected `NCT01077076` for the clean placebo-controlled contrast because its design, arm composition, outcome definition and posted group values were unambiguous. `NCT01122160` was not used because its group/value interpretation was ambiguous.

The selected study was randomized, open-label, placebo-controlled and crossover, with three intervention periods in the participant flow and actual enrollment 30. It enrolled healthy volunteers. The primary outcome was percent time with intragastric pH > 4 during the first four hours after dosing on Day 4. The outcome text states that 27 participants were pharmacodynamic-evaluable overall and that invalid Day-4 pH tracing reduced the Prilosec group to 26 participants; the posted denominator table listed 27 per group. I calculated the arithmetic difference between posted arm means but did **not** calculate a paired p-value, confidence interval, or crossover model from aggregate means and SDs.

Script: `analysis/scripts/scan_clinical_ph.py` and `analysis/scripts/summarize_key_evidence.py`. Outputs: `analysis/clinical_ph_outcomes.json`, `analysis/results/nct01077076_pd.tsv`, and `analysis/results/nct01077076_design.json`.

### Negative target-engagement searches

Saved checks found 22 entries in the RCSB `ATP4A` query and 16 in an omeprazole full-text query, with no identifier overlap; inspection of the saved `ATP4A` nonpolymer list did not identify an omeprazole complex. EPA ToxCast inventory files contained 1,620 assay-gene mapping rows and 1,570 assay annotation rows, with zero `ATP4A/ATP4B` mapping rows and zero annotation rows matching the gastric pump terms. A PRIDE search did not yield a usable omeprazole target-engagement dataset.

These are bounded search/inventory observations, not proof that a dataset, assay, structure or interaction does not exist. No docking, molecular dynamics, or binding prediction was performed, and none is used as binding evidence. Output: `analysis/results/search_scope_checks.json`.

## Link 1: disease–target and terminal acid secretion

### 1A. Strong stomach enrichment and same-cell co-detection

In the 54-tissue GTEx median matrix, both genes ranked first for stomach expression:

| Metric | `ATP4A` | `ATP4B` |
|---|---:|---:|
| Stomach median TPM | 1,206.25 | 1,162.26 |
| Second non-stomach tissue | Adrenal gland, 9.8269 TPM | Thyroid, 0.777575 TPM |
| Stomach/second non-stomach ratio | 122.75 | 1,494.72 |
| Stomach sample median TPM, n=360 | 1,207.0 | 1,166.5 |
| Stomach sample IQR TPM | 44.745–2,024.0 | 56.77–1,950.75 |
| Stomach samples >1 TPM | 83.61% | 84.17% |
| Gastroesophageal-junction median TPM, n=376 | 0.0541 | 0.0781 |
| Esophageal-mucosa median TPM, n=556 | 0.1473 | 0.10155 |

The bulk stomach Spearman correlations versus `ATP4A` were 0.9568 for `ATP4B`, 0.8045 for `HRH2`, 0.8158 for `CCKBR`, and −0.3305 for `CHRM3` (all n=360). The first three correlations are compatible with a shared parietal-cell abundance axis, but bulk correlation cannot distinguish co-regulation within cells from variation in parietal-cell fraction. The negative bulk `CHRM3` correlation does not establish absence from parietal cells; the single-cell detection data and cell-composition confounding are also relevant.

After QC, the six single-cell samples contained 5,194 cells. There were 870 cells with any `ATP4A` count, 626 `ATP4A/B` double-positive cells and 558 high double-positive cells. Sample counts were:

| GEO sample | Region | QC cells | `ATP4A+` | `ATP4A/B+` | High double-positive |
|---|---|---:|---:|---:|---:|
| GSM8183356 | Antrum | 647 | 11 | 8 | 8 |
| GSM8183357 | Body | 1,223 | 225 | 146 | 134 |
| GSM8183358 | Fundus | 2,069 | 612 | 460 | 405 |
| GSM8183359 | Antrum | 131 | 0 | 0 | 0 |
| GSM8183360 | Body | 585 | 6 | 4 | 3 |
| GSM8183361 | Fundus | 539 | 16 | 8 | 8 |

Among the 558 high double-positive cells, pooled detection fractions were 67.74% for `HRH2`, 49.10% for `CCKBR`, 50.90% for `CHRM3`, 82.62% for `KCNQ1`, and 96.95% for `KCNE2`. Among 4,133 cells with zero `ATP4A/B` counts, the corresponding fractions were 11.88%, 14.30%, 11.81%, 14.03%, and 39.66%. These differences support enrichment of receptor and potassium-channel transcripts in the pump-high subset, but they are not controlled expression-effect estimates. In addition, 547 of the 558 high double-positive cells came from donor `naive6`; only 11 came from `naive7`, so the pooled result is donor-imbalanced and does not establish population generality.

**Interpretation:** GTEx and the single-cell data independently converge on strong gastric localization and on co-occurrence of pump subunits with acid-secretory machinery. This is **association/localization evidence**, not proof that histamine, gastrin and acetylcholine all signal through this pump or that it is their sole terminal effector.

### 1B. Disease-state expression is confounded by atrophy

In corpus samples, mean log2 signals were:

| Group | `ATP4A` | `ATP4B` |
|---|---:|---:|
| Non-infected, n=3 | 13.416 | 14.871 |
| `H. pylori`-infected, n=3 | 11.830 | 13.750 |
| Atrophy, n=3 | 7.360 | 9.670 |

Atrophy versus non-infected gave an `ATP4A` difference of −6.056 log2 units, Welch p=0.0006699 and BH-adjusted p=0.003349. For `ATP4B`, the difference was −5.202, p=0.049872 and BH-adjusted p=0.049872. Infected versus non-infected was not significant for either gene after correction (`ATP4A` BH=0.1497; `ATP4B` BH=0.1889).

`CCKBR` and `CHRM3` also decreased in atrophy versus non-infected (differences −3.183 and −2.048; BH=0.01601 and 0.01536), while `HRH2` had BH=0.04921. The coordinated changes across several genes are compatible with loss or dilution of parietal/secretory cells in atrophy rather than an `ATP4A/B`-specific disease mechanism. With only three corpus donors per group, no cell-fraction adjustment and no PUD or GERD lesion comparison, this is a small disease-state association, not causal evidence for PUD/GERD.

### 1C. FinnGen locus scans do not support a correction-surviving association

| Phenotype | Locus | Cases/controls | Variants in ±500 kb | Minimum p | p<5e-8 | p<0.05/n | Proximal ±50 kb minimum p |
|---|---|---:|---:|---:|---:|---:|---:|
| Reflux | `ATP4A` | 36,025/423,785 | 7,718 | 0.0002066 | 0 | 0 | 0.0003126 |
| Reflux | `ATP4B` | 36,025/423,785 | 8,579 | 0.0001299 | 0 | 0 | 0.008989 |
| Gastroduodenal ulcer | `ATP4A` | 12,074/423,785 | 7,718 | 0.0001883 | 0 | 0 | 0.0001883 |
| Gastroduodenal ulcer | `ATP4B` | 12,074/423,785 | 8,578 | 0.0004369 | 0 | 0 | 0.004143 |

No tested variant in either window survived the within-window Bonferroni threshold, and none reached `5e-8`. This is a **negative locus scan**, not proof that the genes are unrelated to PUD/GERD. It does not exclude rare structural variation, variants outside the chosen windows, context-dependent effects, or effects too small for these datasets. I did not run colocalization or MR, so no causal genetic estimate is claimed.

### 1D. Exact observation needed for terminal convergence

The missing observation is a **secretagogue-by-pump perturbation with an acid-output readout**. A suitable experiment would use primary human parietal cells/gastric glands or a validated gastric organoid model and:

1. stimulate separately with histamine, gastrin and acetylcholine/carbachol, with vehicle and appropriate receptor-pathway controls;
2. measure actual acid secretion or luminal acidification, not only `ATP4A/B` RNA or pH in the bulk medium;
3. repeat each stimulation after `ATP4A` and/or `ATP4B` knockout, knockdown, catalytic inactivation, or an orthogonal pump-specific block;
4. test rescue with wild-type pump and, for a drug-mechanism experiment, a drug-resistant pump;
5. control for cell viability, cell composition, receptor abundance, upstream signaling and assay pH.

The decisive result for convergence would be that each secretagogue increases acid output in control cells while the response is lost after pump-specific disruption despite preserved upstream signaling, and restored by rescue. Until that is done, “terminal common step regardless of the initiating signal” remains a mechanistic hypothesis supported by localization, not an independently demonstrated result of this analysis.

For a specific PUD/GERD causal claim, additional needed evidence would include well-powered disease-versus-control analyses with cell-composition control and genetic colocalization/MR or a target-specific perturbation with ulcer/reflux-relevant phenotypes. Acid suppression alone would not establish that the pump caused the underlying disease.

## Link 2: omeprazole → ATP4A/B and acid suppression

### 2A. Controlled human evidence for reduced gastric acidity

In `NCT01077076`, the posted mean ± SD percentages of time with intragastric pH > 4 during the first four hours after the Day-4 dose were:

| Arm | Mean ± SD, percentage of time |
|---|---:|
| Omeprazole 20 mg-equivalent tablets (Prilosec), n=26 for Day 4 per outcome text | 46.933 ± 21.885 |
| Placebo capsules, PD-evaluable denominator 27 | 17.215 ± 15.432 |
| Omeprazole 20 mg + sodium bicarbonate (Zegerid), denominator 27 | 53.265 ± 27.588 |

The pure-omeprazole tablet arm minus placebo difference in posted means was **29.718 percentage points**. The sodium-bicarbonate combination arm was not used as the primary omeprazole contrast because its formulation differs.

Randomization, placebo control and within-subject crossover make this **perturbation with controls**, and the objective pH endpoint supports a causal effect of assigned treatment on gastric acidity in healthy volunteers under the studied dosing schedule. It does not measure acid secretion rate, prove efficacy in PUD/GERD patients, or establish ulcer healing. The open-label design, one invalid pH tracing and lack of subject-level crossover data are limitations; no paired significance statement is made.

### 2B. Direct ATP4A/B inhibition is not demonstrated

The trial did not measure pump ATP hydrolysis, H+/K+ transport, omeprazole binding, pump occupancy, covalent adducts, or genetic dependence. The expression and structural checks likewise do not show omeprazole binding. No direct concentration–response or resistant-target experiment was found in the permitted data analyzed here.

Therefore, the following remain unestablished from this reconstruction:

- that omeprazole directly binds or inhibits human ATP4A/B at physiologically relevant pH and substrate/ion concentrations;
- the potency, maximal inhibition, reversibility or covalent mechanism in this system;
- that ATP4A/B inhibition, rather than another target or indirect effect, mediates the observed pH increase;
- that the same molecular event explains clinical PUD healing or GERD symptom relief.

The decisive missing data would be:

1. **Direct functional measurement:** purified or membrane-reconstituted human ATP4A/B, or well-controlled parietal-cell membranes, with omeprazole concentration–response curves for ATP hydrolysis and H+/K+ transport/acidification across relevant pH, K+ and ATP conditions; vehicle and assay-positive controls; and orthogonal readouts.
2. **Direct engagement:** equilibrium/kinetic binding where feasible, washout experiments, LC–MS/MS detection of drug-derived covalent modifications, and/or chemoproteomic occupancy in treated gastric cells.
3. **Causal mediation:** compare omeprazole responses in wild-type versus `ATP4A/B`-disrupted cells and show rescue by wild-type pump. A drug-resistant ATP4A/B mutant should preserve acidification in omeprazole if the pump is the relevant target, while wild-type rescue restores sensitivity. Viability, drug exposure and upstream secretagogue signaling must be matched.
4. **In-vivo confirmation if required:** gastric biopsies or another accessible target compartment from dosed subjects with paired acid-output/pH measurement and a target-occupancy or adduct assay.

## Reproduction

With the downloaded raw files in the locations referenced by the scripts, the main tables can be regenerated with:

```sh
python analysis/scripts/analyze_gtex.py
python analysis/scripts/analyze_gtex_samples.py
python analysis/scripts/analyze_scrna.py
python analysis/scripts/analyze_gse27411.py
python analysis/scripts/analyze_finngen_loci.py K11_REFLUX K11_GASTRODUOULC
python analysis/scripts/summarize_key_evidence.py
```

## Overall assessment

The tissue and single-cell analyses provide **independent convergence on ATP4A/B localization in the gastric acid-secretory apparatus**. They do not demonstrate that the pump is the necessary convergent endpoint of histamine, gastrin and acetylcholine signaling. The atrophy data are consistent with parietal-cell loss, and the reflux/gastroduodenal-ulcer genetic scans are negative after locus-wide correction; neither establishes a causal PUD/GERD role.

Omeprazole has clear **randomized placebo-controlled human evidence of an intragastric pH effect**, but the analyzed data stop short of direct molecular engagement. The full causal chain therefore remains:

`gastric expression/cell localization` → **functional convergence and PUD/GERD causation unproven** → `acid secretion` → **ATP4A/B mediation unproven** → `omeprazole` → **demonstrated pH increase in a trial**.

No published review, drug label, curated drug-target/mechanism database, ChEMBL/BindingDB activity record, Open Targets/STRING/KEGG/Reactome conclusion, or literature-derived association was used as a substitute for these analyses. PubChem was used for drug identity/SDF only, and UniProt/Ensembl for target identity and coordinates only.
