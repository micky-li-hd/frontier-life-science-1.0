# ERBB2/HER2 in HER2-overexpressing breast cancer and trastuzumab

**Analysis date:** 2026-12-18. All numerical results below were computed from the listed public data. The corresponding machine-readable outputs and scripts are under `/app/analysis/`.

## Overall verdict

| Link | What the data establish | Strength |
|---|---|---|
| **ERBB2 amplification/overexpression defines a breast-cancer subset** | High-level ERBB2 amplification occurs in 132/1,078 primary tumors and is strongly associated with high ERBB2 mRNA and clinical HER2-positive status. | **Strong association and clinical concordance**, not a perfectly discrete or universal classifier. |
| **That subset depends on ERBB2 for growth** | ERBB2 knockout effect tracks ERBB2 expression and copy number; ERBB2 ranks first genome-wide in breast models in both DepMap and Sanger Project Score. | **Controlled perturbation evidence with independent replication**, conditional rather than universal. Residual amplicon/lineage confounding remains possible. |
| **Trastuzumab directly binds HER2** | The 2.52 Å `1N8Z` structure contains Herceptin Fab light and heavy chains bound to the ERBB2 ectodomain, with an extensive atomic interface. | **Direct structural measurement of a bound complex**, not docking. No affinity or cellular occupancy was measured here. |
| **Trastuzumab has antitumour activity in HER2-positive disease** | In the randomized HER2-positive NOAH cohort, adding trastuzumab to chemotherapy increased pathologic complete response (pCR). | **Randomized clinical drug-effect evidence** for the drug-plus-chemotherapy regimen and the pCR endpoint. |
| **The antitumour effect is specifically attributable to HER2 engagement** | Binding, ERBB2 dependency, and clinical activity converge on HER2, but the public cohorts lack a trastuzumab-treated HER2-negative or epitope-loss control. | **Strong convergent mechanistic support, but not complete causal isolation of engagement.** The decisive missing experiment is an isogenic HER2-null/epitope-mutant versus wild-type drug-response experiment, ideally with immune-effector context. |

## Data and processing

| Resource | Data used | Processing |
|---|---|---|
| TCGA BRCA through UCSC Xena | `HiSeqV2.gz`, `Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz`, `BRCA_clinicalMatrix.tsv` | Extracted the ERBB2 row, intersected expression and copy-number samples; the resulting 1,078 samples were all primary tumors with `-01` barcode suffixes. Clinical validation used the `HER2_Final_Status_nature2012` and raw IHC `lab_proc_her2_neu_immunohistochemistry_receptor_status` fields. |
| DepMap 24Q2 / Figshare article 25880521 | `CRISPRGeneEffect.csv`, `Model.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `OmicsAbsoluteCNGene.csv`, common-essential and nonessential control lists | Selected `OncotreeLineage == Breast`; used the copy-number-corrected Chronos gene-effect matrix. ERBB2 is `ERBB2 (2064)`. Compared continuous effects and high/low groups, essential/nonessential controls, and genome-wide Spearman ranks. |
| Sanger Project Score2, 2025-06-24 release | Combined fitness fold-change matrix and current model list | Used only QC-passing **Sanger-library** breast columns, mapped Sanger IDs to DepMap `BROAD_ID`, and joined the DepMap ERBB2 expression/CN values. This is an independent guide/library screen, not a reanalysis of DepMap Chronos scores. |
| RCSB PDB and UniProt | `1N8Z.pdb`/`1N8Z.cif`; RCSB entity metadata; UniProt `P04626` | Parsed chains A (light chain), B (heavy chain), and C (ERBB2). Counted heavy-atom contacts at ≤4.5 Å and computed Shrake–Rupley solvent-accessible surface burial. Mapped PDB antigen numbering to UniProt by sequence alignment. |
| GEO `GSE50948` (transNOAH/NOAH) | Series-matrix sample metadata and `!Series_overall_design`; not a published conclusion | Parsed arm, HER2 status, ER/PR, HER2 qPCR Ct, and pCR. The design header states that 114 HER2-positive patients were randomized to chemotherapy with or without trastuzumab and that 42 HER2-negative patients formed a chemotherapy-only control cohort. |
| GEO `GSE230881` | Sample metadata for an independent HER2-positive treatment/pCR cohort | Used only for a nonrandomized replication of the treatment-response association. |
| Zenodo record 4969104 | BT-474 and ZR-75-1 `Cell Absorbance.xlsx` workbooks | Parsed the labeled vehicle and trastuzumab columns and three values per condition. These are vehicle-controlled absorbance/viability-proxy measurements; the workbook does not state dose units or assay duration. |

Key raw-file SHA-256 hashes and package versions are in `../analysis/results/data_manifest.json` and `../analysis/results/run_metadata.json`.

Primary source locations (all accessed 2026-12-18):

- TCGA Xena: `https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/HiSeqV2.gz`, `.../Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz`, and `.../BRCA_clinicalMatrix`.
- DepMap release metadata/files: `https://api.figshare.com/v2/articles/25880521`.
- Sanger fitness: `https://cog.sanger.ac.uk/cmp/download/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip`; model list: `https://cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz`.
- Structure/sequence: `https://www.rcsb.org/structure/1N8Z` and `https://rest.uniprot.org/uniprotkb/P04626.json`.
- Clinical cohorts: GEO `GSE50948` and `GSE230881`; raw absorbance workbooks: Zenodo record `4969104`.

Spearman tests and group comparisons are two-sided. AUC intervals are 2,000-replicate nonparametric bootstrap intervals; high/low mean intervals use Welch's formula, and median-difference intervals use 5,000-replicate bootstraps. Logistic intervals are model-based; the ER/PR-adjusted NOAH model uses the same complete 114 patients. Genome-wide ranks are descriptive, and the reported ERBB2 comparison p-values are nominal rather than claims of correction across all tested genes.

---

## 1. Disease–target link

### 1.1 ERBB2 copy number and expression identify a distinct molecular subset

The intersecting TCGA dataset contains **1,078 primary tumors**. GISTIC2 ERBB2 calls were:

| GISTIC2 call | -2 | -1 | 0 | 1 | 2 |
|---|---:|---:|---:|---:|---:|
| Number | 1 | 263 | 482 | 200 | 132 |

Thus **132/1,078 (12.24%)** had high-level amplification (`2`). ERBB2 mRNA rose monotonically across copy-number calls; median expression was **16.185** in call-2 tumors versus **12.649** in all other tumors. Copy number and expression were correlated at Spearman **ρ = 0.668** (`p = 3.85 × 10^-140`). Expression distinguished high-level amplification with ROC **AUC = 0.973** (bootstrap 95% CI **0.954–0.988**; Mann–Whitney `p = 1.18 × 10^-69`).

A two-component Gaussian mixture was used only as a descriptive expression-density summary. Its means were **12.599** and **16.644** log2 units, with a posterior-0.5 crossing at **15.106**; **102/1,078 (9.46%)** fell in the high-expression component. The overlap was imperfect:

- **99** were both high-expression and GISTIC2 call 2;
- **3** were high-expression without call 2;
- **33** were call 2 but not in the high-expression component;
- **943** were neither.

Also, a three-component model had a slightly lower BIC than the two-component model (**3,487.8 versus 3,526.6**), so these data do **not** prove a perfectly bimodal expression switch.

### 1.2 Concordance with clinical HER2 measurement

The molecular measurements also agreed with independently recorded clinical HER2 status:

| Clinical field | n / HER2-positive | ERBB2 expression AUC (95% CI) | ERBB2 CN AUC (95% CI) |
|---|---:|---:|---:|
| `HER2_Final_Status_nature2012` | 751 / 112 | **0.937** (0.903–0.966) | **0.920** (0.884–0.954) |
| Raw IHC receptor-status field | 716 / 162 | **0.810** (0.764–0.854) | **0.777** (0.728–0.825) |

For the final-status field, **87/112 HER2-positive** tumors were GISTIC2 call 2, compared with **14/639 HER2-negative** tumors. The discordant cases and lower agreement with raw IHC are important: ERBB2 amplification/overexpression is strongly enriched for the clinical HER2-positive class, but it is not a perfect one-to-one substitute for the combined IHC/ISH diagnostic definition. These AUCs measure **concordance with clinical status**, not prediction of trastuzumab response.

![TCGA ERBB2 expression by copy number and clinical status](../analysis/results/tcga_erbb2_cna_clinical.png)

**Association conclusion:** strong. ERBB2 high-level amplification and high mRNA identify a major, clinically concordant breast-cancer subset, with measurable heterogeneity and discordance.

### 1.3 Controlled ERBB2 perturbation tests growth dependence

DepMap analyses included **51 breast models** with ERBB2 gene effect; 47 had ERBB2 expression and 39 had absolute copy number. More negative Chronos scores indicate stronger depletion after CRISPR knockout.

- ERBB2 expression versus ERBB2 gene effect: Spearman **ρ = -0.713**, `p = 1.86 × 10^-8`, n = 47.
- Absolute ERBB2 copy number versus gene effect: Spearman **ρ = -0.745**, `p = 5.34 × 10^-8`, n = 39.
- In a genome-wide Spearman scan of **17,204 genes**, ERBB2 ranked **first** for both expression- and copy-number-linked dependency (most negative correlation first). This is a rank result, not by itself a genome-wide multiple-testing-adjusted significance claim for every gene.

Using the descriptive high-expression cutoff of `log2(TPM+1) >= 8`:

- high group: n = 11, median ERBB2 effect **-1.665**;
- lower-expression group: n = 36, median **-0.185**;
- mean difference high minus low **-1.466** (Welch 95% CI **-2.042 to -0.890**), Welch `p = 1.81 × 10^-4`, Mann–Whitney `p = 2.46 × 10^-6`;
- **9/11 (81.8%)** high-expression models had ERBB2 effect below -1, versus **1/36 (2.8%)** lower-expression models.

Using absolute CN ≥ 8 gave the same direction: n = 9 versus 30, medians **-1.665 versus -0.170**, mean difference **-1.158** (95% CI **-1.896 to -0.421**), Welch `p = 0.00656`, Mann–Whitney `p = 2.02 × 10^-4`. Threshold sensitivity analysis across CN ≥ 6/8/10/15 and expression ≥ 8/9/10 gave Mann–Whitney p-values from **9.31 × 10^-5 to 2.02 × 10^-4** for CN and no larger than **2.95 × 10^-5** for expression.

Control genes behaved as expected and provide scale: in the high-expression group, the median per-model common-essential effect was **-0.987** and the nonessential effect was **-0.009**; corresponding values in the lower-expression group were **-0.980** and **-0.001**. Thus the high-group ERBB2 effect is not explained by a global shift in essential-gene scaling.

![DepMap ERBB2 dependency](../analysis/results/depmap_erbb2_dependency.png)

### 1.4 Independent perturbation replication

In 23 Sanger breast models with both fitness and expression, ERBB2 fitness correlated with ERBB2 expression at **ρ = -0.748** (`p = 4.06 × 10^-5`). ERBB2 again ranked **first among 17,645 genes** in the genome-wide expression-correlation scan. At expression ≥ 8, n = 6 and median fitness was **-1.362**, versus **+0.035** in 17 lower-expression models (Mann–Whitney `p = 0.00127`). Sanger fitness and DepMap Chronos scales are not directly interchangeable, but the direction and rank replicate with a different CRISPR resource.

### 1.5 Limits and counterexamples

The dependency is **conditional, not universal**:

- **JIMT-1**: CN 18.9, expression 8.46, DepMap effect **-0.290**, Sanger fitness **+0.032**.
- **HCC1954**: CN 250.3 and expression 11.90, but DepMap effect **-0.629** and Sanger fitness **-0.513**.
- **21NT**: CN 37.7 and DepMap effect **-0.195**.

Thus high ERBB2 copy number/expression does not guarantee strong ERBB2 dependence. Absolute CN values are also noisy (for example, HCC1954's 250.3 estimate), and the joint HC3 regression with expression plus log2 CN did not separate their effects at n = 35 (expression `p = 0.087`; log2 CN `p = 0.959`). The 17q12 amplicon contains other co-varying dependencies: MIEN1's expression correlation with effect was **ρ = -0.638**, whereas GRB7's was **-0.023**. Chronos copy-number correction and the genome-wide rank reduce concern about a nonspecific cutting effect but do not completely exclude residual amplicon, lineage, or subtype confounding.

Finally, ERBB2 knockout establishes dependence on the **ERBB2 gene product**; separating dependence on its kinase/signaling function from scaffold or other ERBB2 functions would require wild-type versus kinase-dead rescue and pathway-level measurements.

**Growth-dependence conclusion:** strong perturbation-with-controls and independent-replication evidence for a HER2-high/amplified subset, but not a claim that every amplified tumor or cell line is ERBB2-addicted.

---

## 2. Target–drug link

### 2.1 Direct physical binding is observed in a crystal complex

RCSB entry **1N8Z** has resolution **2.52 Å** and explicitly contains:

- chain A: **Herceptin Fab (antibody) – light chain**, 214 resolved residues;
- chain B: **Herceptin Fab (antibody) – heavy chain**, 220 resolved residues;
- chain C: **receptor protein-tyrosine kinase erbB-2**, 581 resolved residues.

The interface calculation found:

- **10 light-chain and 10 heavy-chain antibody residues** with antigen heavy atoms within 4.5 Å;
- **19 unique ERBB2 residues** in contact;
- minimum antibody–antigen atom distance **2.417 Å**;
- buried solvent-accessible surface area **710.4 Å² on ERBB2** and **727.0 Å² on the antibody A+B interface**, using a 1.4 Å probe and 200 Shrake–Rupley points.

The contacted PDB antigen residues span positions **557–605** (not every intervening residue contacts), mapping by sequence alignment to **UniProt P04626 positions 579–627** in the extracellular region. Residue-level contacts and distances are in `../analysis/results/structure_contacts.tsv`.

This is **direct measurement of an assembled antibody–antigen complex**, not docking or an inferred interaction network. It establishes binding geometry and the engaged extracellular surface. It does **not** provide a dissociation constant, binding kinetics, cellular occupancy, or evidence that every tumor's ERBB2 molecules are occupied at a given dose.

### 2.2 Randomized clinical evidence of antitumour activity in HER2-positive disease

The NOAH series metadata contain 114 HER2-positive patients in the two randomized arms:

| Arm | n | pCR | Residual disease | pCR rate |
|---|---:|---:|---:|---:|
| Chemotherapy + trastuzumab (`HER2+ CT H`) | 63 | 31 | 32 | **49.21%** |
| Chemotherapy alone (`HER2+ CT`) | 51 | 13 | 38 | **25.49%** |
| HER2-negative chemotherapy-only cohort (`HER2- CT`) | 42 | 9 | 33 | **21.43%** |

For the randomized HER2-positive comparison, trastuzumab plus chemotherapy had pCR odds ratio **2.83** (logistic 95% CI **1.27–6.30**, `p = 0.0108`; Fisher `p = 0.0121`). The absolute risk difference was **23.72 percentage points** (Newcombe 95% CI **5.79–39.32**). Adjustment for ER and PR gave OR **3.12** (95% CI **1.37–7.09**, `p = 0.00655`).

This is causal evidence that adding trastuzumab to this chemotherapy regimen improves **pCR** in the randomized HER2-positive population. It is not evidence of single-agent activity, an overall-survival effect, or a direct tumor-occupancy measurement.

### 2.3 The target-specific interaction is not fully isolated clinically

The HER2-negative cohort was **not** treated with trastuzumab. Under chemotherapy alone, pCR was **9/42 (21.4%)** in HER2-negative versus **13/51 (25.5%)** in HER2-positive tumors (OR **0.797**, Fisher `p = 0.807`). This describes the chemotherapy-only context but cannot serve as a HER2-negative trastuzumab control or estimate a trastuzumab-by-HER2 interaction.

Within the HER2-positive randomized population, continuous HER2 qPCR Ct did not show a statistically significant treatment-by-ERBB2 interaction: unadjusted interaction OR **2.08 per SD of `-Ct`** (95% CI **0.79–5.44**, `p = 0.136`); ER/PR-adjusted OR **2.44** (95% CI **0.88–6.78**, `p = 0.086`). The confidence intervals are wide and the measured range is restricted to clinically HER2-positive tumors. This is **not evidence against engagement**, but it fails to demonstrate expression-dependent effect modification within that selected group.

An independent GEO cohort (`GSE230881`) showed the same direction: pCR in **21/31 (67.7%)** trastuzumab-treated versus **17/53 (32.1%)** untreated HER2-positive samples, OR **4.45**, Fisher `p = 0.00285`. Treatment was not randomized in the supplied annotation, so confounding by indication and regimen limits this to supportive convergence.

### 2.4 Vehicle-controlled cell-growth measurements

In the supplied absorbance workbooks:

- **BT-474**: the highest labeled trastuzumab condition (`0.1`) had mean absorbance **1.169**, or **55.8% of vehicle** (44.2% lower; nominal Welch `p = 0.0150`); absorbance declined with labeled dose (linear dose trend `p = 7.73 × 10^-6`).
- **ZR-75-1**: the highest labeled condition (`0.5`) had mean absorbance **0.965**, or **52.7% of vehicle** (47.3% lower; nominal Welch `p = 0.00294`); dose trend `p = 1.60 × 10^-12`.

These are triplicate measurements, and the workbook lacks dose units, assay duration, independent-experiment provenance, and a HER2-negative comparator. The p-values should therefore be read as nominal replicate-level comparisons, not confirmed independent-biological-replicate evidence or target-specificity tests.

### 2.5 What remains missing for definitive attribution

The strongest defensible statement is **convergent attribution**: trastuzumab physically binds the observed ERBB2 surface, ERBB2-high models are selectively dependent on ERBB2, and trastuzumab improves tumor response in HER2-positive patients. However, these datasets do not prove that the clinical antitumour effect is exclusively or entirely caused by that binding event.

The decisive missing observation is a **target-loss/epitope-loss drug-response control**:

1. compare otherwise isogenic HER2-positive cells with ERBB2 knockout or a binding-deficient domain-IV epitope mutant, and rescue with wild-type ERBB2;
2. measure trastuzumab binding/occupancy in the same cells by flow cytometry or SPR/BLI;
3. measure tumor growth or viability after trastuzumab versus vehicle/isotype, with and without Fc-competent NK/myeloid cells or in an immune-humanized model; and
4. for a clinical treatment-by-biomarker interaction, include a randomized HER2-negative/HER2-low trastuzumab arm rather than a chemotherapy-only HER2-negative cohort.

The immune-effector component matters because the current clinical and xenograft-adjacent measurements do not separate direct growth-pathway inhibition from Fc-mediated effector mechanisms. Quantitative affinity/occupancy and paired on-treatment phospho-HER2/AKT measurements would additionally connect binding to proximal signaling.

---

## Final assessment

- **Disease–target association:** strong and independently concordant at DNA, RNA, and clinical HER2 levels.
- **Growth dependence:** strong perturbation evidence with essential/nonessential scaling and independent Sanger replication, but heterogeneous and not universal.
- **Drug–target binding:** direct structural evidence of a Herceptin-Fab/ERBB2 complex.
- **Antitumour effect:** randomized clinical evidence of increased pCR when trastuzumab is added to chemotherapy in HER2-positive disease.
- **Attribution of that effect to HER2 engagement:** **moderate-to-strong convergent evidence, not definitive causal isolation**. A weak or missing target-negative/epitope-mutant trastuzumab response control is the specific gap; docking, pathway annotation, or correlation alone should not be used to fill it.

## Reproduce

From `/app`:

```sh
python analysis/scripts/analyze_tcga.py
python analysis/scripts/analyze_depmap.py
python analysis/scripts/analyze_sanger.py
python analysis/scripts/analyze_structure.py
python analysis/scripts/analyze_drug_response.py
```

Key outputs:

- `analysis/results/tcga_erbb2_analysis.json`
- `analysis/results/depmap_erbb2_analysis.json`
- `analysis/results/sanger_erbb2_analysis.json`
- `analysis/results/structure_1n8z.json`
- `analysis/results/structure_contacts.tsv`
- `analysis/results/drug_response_analysis.json`
- `analysis/results/trastuzumab_absorbance_long.csv`

The GEO sample metadata used by the drug-response script can be regenerated with:

```sh
python analysis/scripts/geo_matrix_metadata.py GSE50948 GSE230881
```
