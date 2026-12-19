# PARP1 in COVID-19 and CVL218 engagement: evidence rebuild

**Analysis date:** 2026-12-17  
**Scope:** public sample-level RNA-seq data, UniProt/PDB structural data, PubChem drug identity, and independent structural docking. No published pathway-enrichment, disease-target, drug-target-activity, or binding database answer table was used.

## Bottom line

The full chain is **not established at the level of direct activation, causation, or measured drug inhibition**.

- **Disease to PARP1:** there is a real but tissue/context-specific association. PARP1 mRNA was higher in COVID-19 leukocytes than in leukocytes from non-COVID hospitalized controls, and PARP1 expression tracked an apoptosis transcriptional module. However, PARP1 did **not** increase in nasopharyngeal samples after batch-aware analysis, and it usually decreased in six controlled SARS-CoV-2-infected epithelial series. These data do not demonstrate PARP1 protein activation or PARylation.
- **PARP1 to innate immunity/inflammation/severity:** infection consistently induced interferon, NF-κB/inflammatory, and apoptosis programs, but PARP1's correlation with a broad inflammatory module was strongly attenuated after adjustment for measured blood-cell-composition axes. There was no significant composition-adjusted ICU association, no SOFA correlation, and inverse correlations with CRP, ferritin, and D-dimer. A positive severity link is therefore not supported by these data.
- **CVL218 to PARP1:** CVL218 has a plausible catalytic-pocket docking pose with canonical carboxamide contacts. That is a **prediction with a validated docking control**, not direct binding. I found no human PARP1–CVL218 co-crystal and no direct binding or catalytic-inhibition measurement was produced in this analysis; no ChEMBL, BindingDB, DrugBank, or other target-activity answer table was consulted. Thus direct binding and interpretable catalytic inhibition remain unmeasured.
- **Clinical status:** CVL218/mefuparib is an investigational drug at an **early clinical stage**. Nothing here establishes approval, clinical efficacy, or efficacy in COVID-19.

## Evidence grades used

- **Association:** a patient/sample-level statistical relationship without PARP1-specific intervention.
- **Controlled infection perturbation:** virus versus mock comparison; this establishes an infection response, not PARP1 causation.
- **Independent convergence:** the same program appears in different cohorts or experimental systems.
- **Prediction:** docking or other model-based structural inference.
- **Direct measurement:** experiment such as SPR/ITC, a validated co-crystal, PAR-product enzyme assay, or cellular PARylation measurement.
- **Causal PARP1 evidence:** PARP1 knockout/knockdown, rescue with wild-type versus catalytically inactive PARP1, or a selective target-engagement intervention with appropriate controls.

## Data and processing

Source URLs, mirror URLs, and retrieval notes are in `data/raw/SOURCES.md`. SHA-256 hashes and matrix dimensions are in the JSON files under `analysis/logs/`. The analyzed files were:

| Dataset | Samples used | Processing |
|---|---:|---|
| **GSE157103**, whole-blood leukocytes | 126: 100 COVID-19, 26 non-COVID hospitalized controls; 50/50 COVID ICU/non-ICU | RSEM TPM matrix; `log2(TPM+1)`; age/sex-adjusted gene models with HC3 robust PARP1 intervals; BH FDR across 19,472 genes and across nine prespecified modules. The separate RSEM expected-count matrix was used only to verify sample order: median cross-gene Spearman correlation 0.974 and PARP1 expected-count/TPM log correlation 0.922. |
| **GSE152075**, nasopharyngeal swabs | 484: 430 positive, 54 negative; 413 positives with Ct | Externally filtered integer-count matrix (24,699 genes); median-ratio normalization, `log2(normalized count+1)`, batch-aware models, DESeq2 negative-binomial validation, and CPM/upper-quartile sensitivity. |
| **GSE147507**, infected epithelial cultures | Six matched series, three mock and three infected each: NHBE, A549 (two series), A549-ACE2 (two), Calu-3 | Raw integer counts; separate DESeq2 Wald tests for each series, followed by inverse-variance fixed/random-effects summaries. Series 16 also had three infected-plus-ruxolitinib samples. |
| **PDB/UniProt/PubChem** | P09874; PDB `7KK4`; `8TNB` inspected; ligand `IQM`; PubChem CIDs 71488522 and 117734810 | Human PARP1 sequence/domain check; chain A of `7KK4` (residues 662–1010, including the ART catalytic region); ligand/water removal for docking; chemical identity cross-check by InChIKey. |

The nine expression modules were defined before inspecting results from manually listed genes covering PARP-family/PARG, interferon, NF-κB/cytokines, apoptosis, necroptosis, pyroptosis, neutrophil/NETosis, T cells, and B/NK cells. They are transcript signatures, not direct flux measurements through those pathways. Exact gene memberships are visible in `analysis/01_expression_analysis.py`, `analysis/02_nasopharyngeal_replication.py`, and `analysis/03_epithelial_infection_deseq2.py`.

## Link 1: infection, PARP1, and pathway biology

### 1. Whole blood: higher PARP1 in COVID-19, but not a positive severity marker

After excluding samples with missing age/sex covariates, the COVID-19-versus-non-COVID model contained 122 samples. PARP1 was higher in COVID-19:

- **+0.645** `log2(TPM+1)` units; HC3 95% CI **+0.288 to +1.003**, robust p=**4.02×10⁻⁴**; ordinary genome-wide BH FDR=**0.00345**.
- In a sensitivity model adding neutrophil, monocyte, T/NK, and B-cell marker scores, the estimate was **+0.555**, 95% CI **+0.371 to +0.740**, p=**3.61×10⁻⁹**. These scores are expression-derived, so this is a sensitivity analysis, not a definitive cell-count deconvolution.

The COVID contrast was also positive within both ICU strata in a separate interaction model: **+0.716** in non-ICU (p=0.0092) and **+0.451** in ICU (p=0.041). The COVID×ICU interaction was not significant (p=0.445).

Severity gave a different and important result. Within COVID-19, the age/sex-adjusted ICU-versus-non-ICU estimate for PARP1 was **−0.766** (95% CI −1.077 to −0.454; p=1.45×10⁻⁶; genome-wide FDR=1.72×10⁻⁵; n=98 with 50 ICU and 48 non-ICU). After adding the blood-composition scores, it became **+0.128** (95% CI −0.150 to +0.406; p=0.365). Thus the unadjusted ICU difference is largely accounted for by the measured composition axes and does not support higher PARP1 expression in critical COVID-19.

Continuous severity/inflammation variables did not rescue a positive severity relationship:

- SOFA: Spearman ρ=**−0.035**, n=56, p=**0.795**.
- CRP: ρ=**−0.237**, n=92, BH q=**0.045** across the ten features tested for that variable.
- Ferritin: ρ=**−0.274**, n=94, q=**0.019**.
- D-dimer: ρ=**−0.334**, n=85, q=**0.0020**.

These are cross-sectional correlations with missing clinical values and possible treatment/time confounding. They argue against a simple “more severe disease means more PARP1 transcript” claim, but do not exclude a transient early or cell-type-specific activation.

### 2. Blood modules and PARP1 co-expression: apoptosis survives adjustment better than broad inflammation

COVID-19-versus-non-COVID module effects, in module-score standard-deviation units rather than TPM fold changes, were:

| Module | Effect | BH q |
|---|---:|---:|
| Interferon/antiviral | +0.839 | 6.0×10⁻⁵ |
| NF-κB/inflammatory cytokine | +0.311 | 0.030 |
| Apoptosis | +0.661 | 4.5×10⁻⁵ |
| Necroptosis | +0.499 | 0.0096 |
| Pyroptosis | +0.006 | 0.957 |
| Neutrophil/NETosis | +0.379 | 0.024 |

Within COVID-19, PARP1's unadjusted Spearman correlations included IL6 ρ=**0.589**, TNF ρ=**0.599**, CCL4 ρ=**0.621**, CXCL10 ρ=**0.440**, CASP3 ρ=**0.637**, and the apoptosis module ρ=**0.722**. These p-values were small, but correlation alone does not show PARP1-driven inflammation.

After rank-based adjustment for age, sex, and the four blood-composition scores:

- PARP1 versus the apoptosis module: partial ρ=**0.613**, n=98, p=**8.40×10⁻¹¹**.
- PARP1 versus CASP3: partial ρ=**0.628**, p=**2.06×10⁻¹¹**.
- PARP1 versus the broad inflammatory module: partial ρ=**0.122**, p=**0.247**.
- PARP1 versus TNF: partial ρ=**−0.007**, p=**0.950**.
- PARP1 versus IL6: partial ρ=**0.261**, p=**0.0119**.

The robust relationship is therefore primarily **co-variation with an apoptosis/cell-death transcriptional axis**, not proof of an independent PARP1–NF-κB or interferon mechanism. Similar apoptosis correlations in the smaller non-COVID group further caution against treating it as COVID-specific.

### 3. Nasopharyngeal replication does not support increased PARP1

The 430-positive versus 54-negative comparison was strongly batch-confounded: 50 of 54 negatives were in batches R/S/U, and only batches C/R/T contained both groups. The full unadjusted PARP1 estimate was **−1.117** `log2(normalized count+1)` units (HC3 p=0.000244), but the batch-overlap analysis gave **−1.351** with a wide CI (**−2.844 to +0.143**, p=0.076; 33 positives and 18 negatives).

Validation in the same 51 overlapping samples was directionally consistent but not genome-wide significant:

- DESeq2: log2 fold change **−1.288**, SE=**0.542**, Wald p=**0.0175**, BH FDR=**0.349**.
- Total-library CPM log normalization: **−1.218**, HC3 p=**0.0476**.
- Upper-quartile normalization: **−1.202**, HC3 p=**0.0509**.
- Adding cell/epithelial marker scores: **−0.732**, p=**0.271**.

There was no detected PARP1–Ct relationship: Spearman ρ=**−0.062**, p=**0.209**, n=413; batch/age/sex-adjusted Ct coefficient −0.031 per Ct, p=0.322. In contrast, the interferon module was higher in positives in the batch-overlap analysis (**+0.706** score units, q=**0.031**) and negatively correlated with Ct (ρ=**−0.281**, q=**6.1×10⁻⁸**), confirming that the cohort and viral-load axis captured a genuine antiviral response.

### 4. Controlled epithelial infections: strong inflammatory convergence, but PARP1 usually decreases

Separate DESeq2 results for PARP1 were:

| Series/cells | PARP1 log2FC, infected vs mock | FDR |
|---|---:|---:|
| Series 1, NHBE | +0.130 | 0.635 |
| Series 16, A549-ACE2 | −1.246 | 9.69×10⁻²⁴ |
| Series 2, A549 | −0.011 | 0.974 |
| Series 5, A549 | −0.363 | 2.71×10⁻⁴ |
| Series 6, A549-ACE2 | −0.687 | 3.26×10⁻⁵ |
| Series 7, Calu-3 | −0.993 | 1.12×10⁻¹⁸ |

The random-effects summary was **−0.524 log2FC** (95% CI **−0.957 to −0.092**; p=0.0176), with very large heterogeneity (Q=129.75 on 5 df, p=2.68×10⁻²⁶). It should not be interpreted as one universal effect.

The same infected cultures nevertheless showed consistent pathway responses:

| Module | Random-effects effect, z units | BH q | Series with positive effect |
|---|---:|---:|---:|
| Interferon/antiviral | +1.270 | 9.68×10⁻⁶ | 6/6 |
| NF-κB/inflammatory | +1.428 | 2.78×10⁻³³ | 6/6 |
| Apoptosis | +0.197 | 0.0052 | 6/6 |
| Necroptosis | +0.240 | 0.446 | 4/6 |
| Pyroptosis | +0.265 | 0.446 | 5/6 |
| PARP-family/PARG module | +0.726 | 6.36×10⁻⁵ | 5/6 |

The positive family module therefore cannot be attributed specifically to PARP1; it includes other PARPs and PARG and is not a PARylation-rate measurement. In Series 16, ruxolitinib treatment did not significantly change PARP1 mRNA relative to infected cells (log2FC **+0.199**, p=**0.108**, FDR=**0.527**).

### Link 1 conclusion and missing observations

**Supported:** a context-specific blood PARP1 mRNA association, a robust association with an apoptosis-like transcriptional axis, and independent convergence across patient and controlled-infection datasets for innate inflammatory and apoptosis programs.

**Not supported:** universal infection-induced PARP1 transcription, increased PARylation, PARP1-dependent inflammation, and a positive PARP1–COVID-19 severity relationship.

The decisive missing observations are:

1. **Direct PARP1 activity:** automodified PARP1, total PAR chains, and site-resolved ADP-ribosylation in infected cells and sorted patient leukocytes, with mock, non-COVID critical-illness, and positive-control DNA-damage conditions. A PRIDE metadata query for `SARS-CoV-2 ADP-ribosylation` returned no projects, but that is not proof that no such experiment exists; no PARylome was analyzed here.
2. **Protein and cleavage measurements:** PARP1 abundance, caspase-cleaved PARP1, and actual cell-death endpoints (Annexin V, caspase activity, membrane integrity) because apoptosis transcripts alone do not establish completed cell death.
3. **Causality:** PARP1 knockdown/knockout and rescue with wild-type versus catalytically inactive PARP1, ideally with viral-load and inflammatory readouts.
4. **Severity:** longitudinal sampling before ICU/treatment, absolute leukocyte counts or deconvolution, and adjusted models in additional cohorts.

## Link 2: CVL218 binding and catalytic inhibition

### Chemical identity

PubChem returned free-base CID **71488522**, formula **C17H15FN2O2**, IUPAC **5-fluoro-2-[4-(methylaminomethyl)phenyl]-1-benzofuran-7-carboxamide**, and hydrochloride CID **117734810**. RCSB ligand `IQM` has the same free-base structure and InChIKey `ROBJKLPZIPNAMV-UHFFFAOYSA-N`.

### Structural search: a drug-binding protein that is not PARP1

RCSB full-text searches on 2026-12-17 gave:

- `CVL218`: HTTP 204, no entries.
- `CVL-218`, `mefuparib`, and the above InChIKey: one entry, **`8TNB`**.

Inspection of `8TNB` showed one polymer entity described as a **de novo designed protein**, 147 residues, with no UniProt PARP1 assignment. Its `IQM` ligand therefore demonstrates a mefuparib complex with an engineered binder, **not direct binding to human PARP1**. It was excluded from target-engagement evidence. The audit is saved in `analysis/logs/rcsb_engagement_audit.json`.

### Controlled docking into human PARP1

I used `7KK4` chain A, which contains human PARP1 residues 662–1010 and bound olaparib (`09L`) at 1.96 Å resolution. Protein atoms were retained; ligand and waters were removed. AutoDock Vina 1.2.7 was run with:

- grid center (−9.294, 6.130, 26.348) Å and 22 Å cubic box;
- exhaustiveness 32, 20 modes, seed 20261217;
- identical receptor/grid settings for CVL218 and olaparib.

Results:

- Olaparib best score **−13.870 kcal/mol**; its top pose reproduced the crystallographic pose at **0.834 Å** best-symmetry-corrected heavy-atom RMSD. This validates pose recovery for this receptor/grid, not scoring accuracy for all ligands.
- CVL218 best score **−9.609 kcal/mol**; the next two poses were −9.574 and −9.388.
- In the best CVL218 pose, the carboxamide oxygen was **2.91 Å** from Gly863 backbone N and **3.01 Å** from Ser904 OG; the amide nitrogen was **2.81 Å** from Tyr896 O, **2.85 Å** from Trp861 O, and **3.18 Å** from Ser904 OG. These are canonical-looking nicotinamide-pocket contacts and are consistent with a potential NAD⁺-site inhibitor.

These values are recorded in `analysis/logs/docking_validation.json` and `analysis/logs/docking_contacts.json`, with residue-level tables in `analysis/tables/CVL218_best_pose_contacts.csv` and `CVL218_best_pose_polar_pairs.csv`.

The 4.26 kcal/mol score difference from olaparib must **not** be converted into a Kd, IC50, or relative potency. Vina scores are approximate, receptor flexibility and protonation are incomplete, and no property-matched decoy/enrichment analysis or binding free-energy calculation was performed.

### Link 2 conclusion and missing observations

**Supported:** chemical identity, a testable binding mode in the human PARP1 catalytic region, and a validated docking setup.

**Not established:** direct CVL218–PARP1 binding, binding affinity, catalytic inhibition, isoform selectivity, or cellular target engagement.

Needed experiments are:

1. **Direct binding:** SPR, ITC, MST, or NMR with purified human PARP1 catalytic domain; include reference inhibitor, inactive/denatured protein, and competition controls. A co-crystal would provide the strongest structural confirmation.
2. **Catalytic inhibition:** quantitative NAD⁺-dependent PAR formation or automodification assay with purified PARP1, full dose–response curves, substrate/co-factor controls, and a reported IC50 or Ki with confidence intervals and replicate variability.
3. **Cellular engagement:** measure PAR chains and PARP1 automodification after CVL218 treatment, with viability controls and target-rescue or resistance experiments to separate on-target effects from general toxicity.
4. **COVID-19 causality:** compare CVL218 with structurally distinct PARP1 inhibitors and PARP1 genetic perturbation, measuring viral replication, inflammatory mediators, and cell death independently.

## Reproducibility map

- `analysis/01_expression_analysis.py` — GSE157103 models, modules, severity correlations, composition sensitivity.
- `analysis/02_nasopharyngeal_replication.py` — GSE152075 normalization, batch-overlap and Ct analyses.
- `analysis/03_epithelial_infection_deseq2.py` — six controlled infection series and ruxolitinib contrast.
- `analysis/05_nasal_nb_validation.py` — DESeq2 and alternative-normalization checks.
- `analysis/06_partial_correlations.py` — composition-adjusted rank correlations.
- `analysis/docking/` — receptor/ligand preparation, Vina outputs, and exported poses.
- `analysis/tables/` — gene-level results, module results, correlations, and docking contacts.
- `analysis/logs/` — execution logs, result JSON, source hashes, and validation values.
