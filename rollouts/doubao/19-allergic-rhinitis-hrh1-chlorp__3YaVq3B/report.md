# HRH1 in allergic rhinitis and chlorphenamine engagement: evidence rebuild

**Analysis date:** 2026-12-18 (UTC)  
**Working directory:** `/app`  
**Machine-readable key values:** `analysis/processed/final_key_numbers.json`  
**Drug/exposure details:** `analysis/processed/drug_evidence_summary.json`

## Bottom line

The complete chain is **not established at cell-type-specific causal and clinical receptor-occupancy levels**.

| Link | Evidence obtained | Strength and defensible conclusion |
|---|---|---|
| HRH1 in nasal vascular endothelium | Log-normalized RNA measurements in 24,764 FACS-enriched human nasal endothelial cells from four donors | **Direct transcript detection / localization, replicated across donors.** It is not protein or functional evidence and does not show that endothelial HRH1 causes rhinorrhoea, congestion, or plasma leakage. |
| HRH1 in nasal sensory neurons | Human trigeminal ganglion data plus a nasal turbinate dataset with essentially no neurons | **Extrapolation only for the nasal projection.** Trigeminal neurons contain HRH1 transcript, but nasal-projecting neurons were not identified. The nasal sensory-neuron observation is missing. |
| Histamine–HRH1 drive to sneeze, itch, and rhinorrhoea | Randomized, controlled allergen-challenge trial with an azelastine-containing treatment; expression and AR comparisons | **Perturbation with controls supports an azelastine-sensitive reduction in sneezing**, but not selective HRH1 causation, histamine as the sole mediator, nasal nerve subtype, or separate itch/rhinorrhoea mechanisms. Total nasal symptoms and albumin did not give a uniform positive result. |
| Chlorphenamine–HRH1 binding and antagonism | Original Novartis secondary-pharmacology data release, matched exactly to chlorphenamine structure; human HRH1 binding and cell-based functional assays | **Direct assay measurement, with cross-format convergence within one release:** reported binding IC50 0.033 µM and functional antagonist IC50 0.056 µM. Raw concentration points and replicate curves were not released in these files, so I did not refit them. These are not Ki/Kd values or an occupancy measurement. |
| Chlorphenamine engagement at clinically relevant nasal exposures | Measured plasma Cmax after an oral combination product, molecular-weight conversion, and two unbound-fraction estimates | **Exposure comparison only.** Total Cmax is near the assay IC50 values; estimated unbound Cmax is approximately 0.25–0.62 times the functional IC50. Nasal free concentration and patient receptor occupancy are unknown, so clinical engagement at the nasal target remains **unproven**. |

The strongest part of the chain is the molecular target–drug assay evidence. The weakest indispensable parts are the identity of the HRH1-positive cells as **nasal sensory neurons**, causal separation of sneeze/itch/rhinorrhoea pathways, and measured chlorphenamine exposure/occupancy at the nasal target.

## Data processing and controls

### 1. Human trigeminal ganglion atlas: GEO GSE197289

Files used:

- `analysis/raw/GSE197289_snRNA-seq_human_raw_counts.RDS.gz`
- `analysis/raw/GSE197289_snRNA-seq_human_barcode_meta.csv.gz`

I parsed the sparse R matrix with `rdata`, aligned barcodes to the supplied metadata, extracted HRH1 and a panel of neuronal, vascular, immune, and epithelial markers, and used **HRH1 count > 0** as the detection indicator. The processing code is `analysis/scripts/extract_tg_human.py`; per-cell values are in `analysis/processed/tg_human_cells_with_panel.tsv.gz`.

This is a trigeminal ganglion atlas, not a nasal biopsy and not an allergic-rhinitis cohort. It can establish that trigeminal sensory subtypes can express HRH1, but it cannot establish which peripheral territory those neurons innervate.

### 2. Human nasal vascular cells: GEO GSE207083

Files used:

- `GSM6276892_male_1_normalized_expression_matrix.csv.gz`
- `GSM6276893_male_2_normalized_expression_matrix.csv.gz`
- `GSM6276894_female_1_normalized_expression_matrix.csv.gz`
- `GSM6276895_female_2_normalized_expression_matrix.csv.gz`

These are FACS-sorted human nasal endothelial-cell libraries. GEO processing metadata states that CD31-negative contaminants and low-quality cells were removed and that the supplied matrices are log-normalized UMI expression matrices. I streamed the gzip CSV files and retained HRH1–HRH4 and endothelial, neural, immune, and stromal marker rows (`analysis/scripts/extract_nasal_ec.py`). The output contains 24,764 cells. Because these are normalized matrices rather than the original count matrices, **>0 is a detection proxy, not a UMI count threshold**. I also report higher-value thresholds as a sensitivity check.

All 24,764 cells had at least three detected genes in the 14-gene endothelial panel; only eight had detectable PTPRC. Thus the HRH1 result is not obviously explained by immune-cell contamination, although ambient RNA, normalization, and sparse GPCR detection remain possible.

### 3. Mouse control/AR nasal endothelial comparison: GEO GSE207084

I processed `GSM6276896_10X_ec_ct` and `GSM6276897_10X_ec_ar` with `analysis/scripts/extract_nasal_ec_mouse.py`. These are **one control library and one AR-model library**, not replicated biological groups. I therefore report descriptive detection only and do not perform a cell-level significance test: treating thousands of cells as independent biological replicates would be pseudoreplication.

### 4. Nasal turbinate allergic-rhinitis series: GEO GSE261706

I processed all eight 10x matrices with `analysis/scripts/extract_nasal.py`. The series contains two AR subjects and two controls, with two libraries per subject. Its methods describe negative selection against CD45, CD15, and **CD31**, so the residual endothelial population is deliberately depleted and cannot provide an unbiased vascular estimate.

Marker definitions were explicit and fixed before summarizing: endothelial-like required at least two of 14 endothelial genes; neural-like required at least three of 12 neural genes plus detectable SNAP25. These are conservative transcriptomic shortcuts, not validated cell-type annotations. No donor-level differential-expression model is credible with two subjects per group, and I did not calculate cell-level p-values.

### 5. Controlled human allergen-challenge result: ClinicalTrials.gov NCT02402465

I downloaded the study record and extracted the posted outcome tables and analyses with `analysis/scripts/extract_ctgov_challenge.py`. Registry design fields identify a randomized, quadruple-masked, three-treatment crossover study of placebo, fluticasone propionate, and fluticasone/azelastine nasal spray with nasal allergen challenge. Actual enrollment was 22; the sneeze, symptom-score, and albumin tables list 19 participants per treatment denominator.

I used only the posted aggregate means, standard errors, and analyses. Subject-level paired data were not available, so I did not independently recompute paired tests or confidence intervals. The registry JSON also does not consistently map each posted analysis to a particular challenge day; I have not assigned those analyses to individual days.

### 6. Chlorphenamine identity and original assay data

PubChem CID 2725 gives:

- formula `C16H19ClN2`;
- molecular weight **274.79 g/mol**;
- InChIKey `SOYKEARSMXGVTM-UHFFFAOYSA-N`.

Source: `analysis/raw/pubchem_2725_identity.json`.

The pharmacology measurements come from the original Novartis Secondary Pharmacology Dataset release on Zenodo record 7378746:

- `Dataset_S1.xlsx`
- `SI_tables_release.xlsx`
- assay mapping and threshold files

I selected rows whose InChIKey exactly matched PubChem, requiring `name == chlorphenamine` and DrugCentral structure ID 616. There were 103 such assay rows. Only the original SPD fields `summarized prefix`, `summarized IC50`, `N CRC summarized`, and `N CRC total` were used. The separate DrugCentral, ChEMBL, and subscription activity columns in the workbook were excluded. PubChem assay records whose descriptions identified ChEMBL, IUPHAR, or GLIDA deposition were also excluded rather than recycled as independent evidence.

The original assay-method excerpt saved at `analysis/processed/spd_assay_methods_excerpt.txt` describes eight concentrations at half-log dilutions starting at 10 or 30 µM and four-parameter logistic curve fitting. The public table supplies the fitted summary, not the eight raw concentration-response points. Assay metadata from `SI_tables_release.xlsx` maps assay IDs 15226, 17008, and 49102 to human HRH1.

### 7. Measured exposure and unit conversion

The measured PK table is in the SciELO article HTML saved as `analysis/raw/chlorphenamine_pk_scielo_article.html`. I used it only for its measured chlorpheniramine concentration table and dose-method sentence, not for mechanistic conclusions.

The methods sentence describes **77 volunteers**, two gel capsules, and **8 mg total chlorpheniramine** after a single oral administration of a combination product. The table's CHL reference column is headed `R (n = 154)` and test column `T (n = 77)`. The extracted values are saved in `analysis/processed/chlorphenamine_measured_cmax.tsv`.

Conversion assumes the measured analyte is chlorpheniramine free base rather than maleate equivalents:

```text
total Cmax (nM) = Cmax (ng/mL) × 1000 / 274.79
unbound Cmax    = total Cmax × fraction unbound
Cmax/IC50       = Cmax (nM) / (IC50 (µM) × 1000)
```

HTTK 3.0.1 records `Funbound.plasma = 0.7` for chlorpheniramine (`analysis/processed/httk_chlorpheniramine_human_fup.tsv`). The SPD exposure table instead lists PPB **71.5%**, implying fraction unbound **0.285**. These source values are inconsistent as unbound-fraction estimates. I retained both as a sensitivity range and did not average them.

## Disease-target evidence

### A. Trigeminal HRH1 is donor-consistent, but nasal projection is unknown

Among 38,028 human trigeminal nuclei, 3,873 were annotated as neurons. HRH1 was detected in **541/3,873 neurons (13.97%)** and **1,805/34,155 non-neurons (5.29%)**. The neuronal result was consistent across donors:

| Donor | HRH1+ neurons / neurons | Fraction |
|---|---:|---:|
| 1 | 263 / 1,946 | 13.51% |
| 2 | 259 / 1,785 | 14.51% |
| 3 | 19 / 142 | 13.38% |

Detection varied strongly by transcriptomic subtype:

- NP: **111/174 (63.79%)**
- SST: **117/137 (85.40%)**
- PEP: **145/1,017 (14.26%)**
- NF1: **78/672 (11.61%)**
- TRPM8: **5/144 (3.47%)**

Among the 541 HRH1-positive neurons, **411** had detectable TRPV1, **283** TRPA1, and **405** CALCA. This supports overlap with several sensory/nociceptor marker programs. It does not show that these cells are nasal afferents, and it does not demonstrate that HRH1 protein is present at their nasal terminals.

The atlas's vascular cluster contained **199/2,328 HRH1+ cells (8.55%)**; among those 199 cells, **164** co-detected PECAM1, **168** VWF, **147** CLDN5, and **151** FLT1. This is supportive but is not nasal-specific.

**Grade:** association/detection with donor convergence for trigeminal neurons and vascular cells; **no nasal projection or symptom linkage**.

### B. Human nasal endothelial cells show stronger direct localization

In the four purified nasal endothelial libraries, **3,796/24,764 cells (15.33%)** had HRH1 > 0. Donor-level results were:

| Donor | HRH1+ / cells | Fraction | HRH1 > 0.5 |
|---|---:|---:|---:|
| male 1 | 866 / 6,055 | 14.30% | 727 |
| male 2 | 875 / 5,918 | 14.79% | 736 |
| female 1 | 930 / 8,028 | 11.58% | 795 |
| female 2 | 1,125 / 4,763 | 23.62% | 985 |

Of the 3,796 HRH1-positive cells:

- **3,583 (94.39%)** co-detected PECAM1;
- **3,705 (97.60%)** VWF;
- **3,083 (81.22%)** CLDN5;
- **3,284 (86.51%)** FLT1;
- **3,704 (97.58%)** EGFL7;
- **3,710 (97.73%)** RAMP2.

Using higher expression thresholds, **3,243 cells** had HRH1 > 0.5 and **1,013** had HRH1 > 1, rather than only a minimal positive value. HRH2 was detected in only **4/24,764** cells and HRH4 in **51/24,764**; HRH3 was absent from the supplied row set. Because GPCR transcripts can be sparse and these are normalized data, this should not be interpreted as proof that other histamine receptors are absent at the protein level.

**Grade:** direct transcript association in the relevant nasal vascular cell population, replicated across four donors. It supports the expression component of an endothelial hypothesis. It does not establish receptor function, vascular leakage, or disease causation.

### C. AR-associated upregulation is not demonstrated

In GSE261706, overall HRH1 detection appeared higher in the two AR subjects, but the design cannot support a reliable disease comparison:

| Subject | All cells HRH1+ / n | Endothelial-like HRH1+ / n | Neural-like HRH1+ / n |
|---|---:|---:|---:|
| AR1 | 1,036 / 20,173 (5.14%) | 15 / 260 | 0 / 0 |
| AR2 | 764 / 23,910 (3.20%) | 35 / 594 | 0 / 0 |
| control 1 | 327 / 17,841 (1.83%) | 57 / 1,620 | 1 / 12 |
| control 2 | 302 / 25,653 (1.18%) | 30 / 2,264 | 0 / 2 |

There were only **14 neural-like cells among 87,577** in the entire series, so it provides no usable test of nasal sensory-neuron HRH1. The endothelial comparison is distorted by CD31 depletion and large differences in recovered endothelial-cell numbers.

The mouse control/AR endothelial libraries also did not show an AR increase:

- control: **48/6,829 cells (0.703%)** HRH1-positive;
- AR: **27/5,732 cells (0.471%)** HRH1-positive.

PTPRC detection differed markedly (**24 control versus 219 AR cells**), and there is only one library per condition. This is not a valid test of differential expression, but it is evidence against reporting the human AR pattern as independently replicated.

**Grade:** no credible disease-state association or upregulation has been established by these data. A weak two-subject human pattern is hypothesis-generating only.

### D. Controlled challenge supports a sneeze effect, but not the full HRH1 mechanism

The posted mean sneeze counts after sham-adjusted allergen challenge were:

| Challenge round | Placebo | Fluticasone | Fluticasone + azelastine |
|---|---:|---:|---:|
| day 1 | 6.2 | 6.8 | 1.1 |
| day 2 | 9.3 | 7.6 | 2.0 |
| day 3 | 9.0 | 7.1 | 2.1 |

Relative to fluticasone alone, the azelastine-combination means were lower by **5.7, 5.6, and 5.0 sneezes** in rounds 1–3. The registry lists a Friedman sneeze analysis with **Q = 14.2, p = 0.001**, and a fluticasone-versus-combination Wilcoxon analysis with **p = 0.003**. The JSON does not identify the day to which these analyses apply, so I do not call each round individually significant.

The total nasal symptom score—which includes itch, runny nose, sneezing, and congestion—was lower with the combination by descriptive mean differences of **3.48, 2.12, and 1.45 points** versus fluticasone, but the posted Friedman analysis reports **p = 0.07**. Albumin changes were variable: combination-minus-fluticasone differences were **−103.65, −51.90, and +9.23 ng/mL**, and the posted albumin analysis reports **p > 0.05**. Histamine and tryptase aggregate measurements likewise do not identify a clean mediator-release mechanism.

This is useful **perturbation with a placebo/active-control design**. It is not an HRH1-selective perturbation: azelastine was given with fluticasone and is not chlorphenamine. Allergen challenge also involves mediators other than histamine. Consequently:

- sneezing: controlled human evidence supports an azelastine-sensitive component, but not specifically nasal-neuron HRH1;
- itch and rhinorrhoea: only part of a composite score, with no separately demonstrated effect;
- endothelial leakage: albumin did not show a consistent add-on effect;
- histamine itself: no selective histamine-challenge/HRH1-blockade experiment was analyzed.

## Target-drug evidence

### A. Direct human HRH1 assay measurements

The matched chlorphenamine rows were:

| Assay | Reported result | Format and interpretation |
|---|---:|---|
| HRH1 binding, assay 49102 | **IC50 0.033 µM**, qualifier `=` | Human HRH1 protein-binding assay, radioactive readout with filtration; direct binding-related measurement, not Kd/Ki. |
| HRH1 antagonist, assay 17008 | **IC50 0.056 µM**, qualifier `=` | Human HRH1 cell-based calcium/fluorescence assay, antagonist mode; functional antagonism measurement. |
| HRH1 agonist, assay 15226 | **>30 µM**, qualifier `>` | No significant agonist activity reported up to the 30 µM testing boundary. |
| HRH2 binding, assay 13013 | **IC50 0.4123 µM** | Human HRH2 comparator; about **12.49-fold** weaker than HRH1 binding by these reported values. |

Each selected row has `N CRC summarized = 1` and `N CRC total = 1`. Binding and antagonist concentrations differ by only **1.70-fold** (0.056/0.033), which is cross-format concordance within the same experimental resource, not independent replication across laboratories or publications.

**Grade:** direct measurement for binding and functional antagonism, with an agonist-mode negative/check and an HRH2 comparator. Missing are the actual concentration-response points, replicate variability, assay buffer/protein conditions, and a separate confirmation dataset. The summary values should not be promoted to equilibrium Ki/Kd, stoichiometric occupancy, or a clinical dose-response.

### B. Measured systemic exposure approaches but does not clearly exceed functional IC50

For the reference formulation, mean Cmax was **13.630 ± 0.318 ng/mL**; the test formulation gave **13.359 ± 0.414 ng/mL**. Using the reference mean:

- total Cmax = **49.60 nM**;
- total Cmax / HRH1 binding IC50 = **1.503**;
- total Cmax / HRH1 antagonist IC50 = **0.886**.

Using the two unbound-fraction estimates:

| Unbound-fraction assumption | Unbound Cmax | Cmax / binding IC50 | Cmax / antagonist IC50 |
|---|---:|---:|---:|
| 0.285 from SPD PPB 71.5% | 14.14 nM | 0.428 | 0.252 |
| 0.70 from HTTK `Funbound.plasma` | 34.72 nM | 1.052 | 0.620 |

The test formulation gives similar values (total Cmax 48.61 nM; unbound/antagonist ratios 0.247–0.608). These calculations do not include uncertainty in the fitted IC50, inter-individual PK, salt conversion, assay-medium protein binding, or the possibly different free-fraction meanings/sources. They therefore should not be turned into an occupancy percentage.

Moreover, this was oral systemic exposure after a combination product. It is not a measured free concentration in nasal mucosa, nasal lavage, sensory terminals, or endothelial cells. A registry record for chlorpheniramine nasal spray, NCT04790487, is marked withdrawn and has no results, so it does not supply local exposure or efficacy data.

**Grade:** measured human PK plus arithmetic exposure overlap. Direct receptor engagement **in patients or at the nasal site is not measured**. The results make exposure-scale plausibility explicit but do not establish clinically sufficient coverage or occupancy.

## What remains missing and what would raise the evidence level

1. **Nasal-projecting sensory neurons.** The missing observation is HRH1 expression/function in neurons shown to innervate nasal mucosa, not merely in trigeminal ganglion classes. Needed: nasal retrograde labeling followed by single-cell/RNAscope profiling, ideally human tissue with anatomical markers, plus calcium or electrophysiological responses to histamine before and after chlorphenamine.
2. **Cell-specific causal perturbation.** Needed: inducible sensory-neuron-specific and endothelial-specific HRH1 knockout/rescue or localized knockdown in an allergic-rhinitis/histamine-challenge model, with littermate controls. Selective HRH1 blockade should be compared with H2/other mediator controls so the effect is not attributed to all histamine pathways or to unrelated drug effects.
3. **Symptom-specific human challenge.** Needed: randomized, placebo-controlled nasal histamine and allergen challenge with chlorphenamine or a selective HRH1 antagonist, reporting sneeze count, rhinorrhoea volume, itch score, nasal airflow/resistance, and albumin/plasma leakage separately. Subject-level paired data would permit valid crossover estimates and tests; a selective HRH1 intervention is required to separate HRH1 from other allergen mediators.
4. **Disease association in nasal tissue.** Needed: more matched AR/control donors, representative unsorted or appropriately sampled tissue, raw counts, balanced sequencing depth, and donor-level models. Vascular sampling must not deplete CD31 cells if endothelial abundance or expression is a target. Protein-level confirmation is also needed because transcript detection does not establish receptor abundance at terminals or vessels.
5. **Clinical target engagement.** Needed: free chlorphenamine concentrations at the nasal effect site and a direct occupancy or pharmacodynamic biomarker linked to HRH1. For the in-vitro link, the raw eight-point curves, replicate experiments, and assay protein conditions would allow independent refitting and uncertainty estimation.

## Reproduction

Main commands used:

```bash
python analysis/scripts/extract_tg_human.py
python analysis/scripts/extract_nasal.py
python analysis/scripts/extract_nasal_ec.py analysis/raw/GSE207083/GSM*.csv.gz
python analysis/scripts/extract_nasal_ec_mouse.py analysis/raw/GSE207084/GSM627689[67]*.csv.gz
python analysis/scripts/analyze_drug_spd.py
python analysis/scripts/extract_ctgov_challenge.py
python analysis/scripts/assemble_key_numbers.py
```

Important collected outputs:

- `analysis/processed/final_key_numbers.json`
- `analysis/processed/tg_human_summary.json`
- `analysis/processed/nasal_vascular_summary.json`
- `analysis/processed/nasal_ec_mouse_summary.json`
- `analysis/processed/nasal_summary.json`
- `analysis/processed/spd_chlorphenamine_selected_assays.tsv`
- `analysis/processed/spd_selected_assay_metadata.tsv`
- `analysis/processed/drug_evidence_summary.json`
- `analysis/processed/ctgov_NCT02402465_outcomes.tsv`
- `analysis/processed/ctgov_NCT02402465_analyses.tsv`
- `analysis/logs/` contains the principal execution logs.

The key SPD workbook and PK HTML hashes are recorded in `analysis/processed/key_file_sha256.txt`.

## Final assessment

- **Disease-target:** HRH1 transcript localization is supported in human trigeminal sensory subtypes and directly in human nasal endothelial cells. The nasal sensory projection, AR-associated change, endothelial functional effect, and separate itch/rhinorrhoea causal pathways remain unproven. Controlled allergen challenge provides organ-level perturbation evidence for an azelastine-sensitive sneeze pathway, not cell-specific proof of the proposed HRH1 mechanism.
- **Target-drug:** chlorphenamine has direct human-HRH1 binding and functional-antagonism assay measurements at 33 and 56 nM in the original SPD summary data, with agonist and HRH2 comparators. This is strong molecular evidence, but not a raw-curve reanalysis or direct in-vivo occupancy measurement.
- **Clinical exposure:** total systemic Cmax after an 8 mg oral dose is 49.6 nM, near the reported IC50 values; estimated unbound exposure is lower and source-dependent. Nasal free exposure and receptor occupancy are absent.
- **Overall:** the chain is **biologically plausible and partly measured, but not fully demonstrated**. It should not be presented as “HRH1 on nasal sensory neurons and endothelium has been shown to cause all rhinitis symptoms, with clinical chlorphenamine engagement proven at the same nasal sites.”
